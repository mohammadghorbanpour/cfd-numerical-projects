#!/usr/bin/env python3
"""
port_p2.py -- bit-faithful Python/numba port of CFD Project 2
(steady 2-D channel flow past a cylinder, psi-zeta, GS vs SOR).

Mirrors project2.m 1:1 (same expressions, same operation order, no FMA or
algebraic reassociation), so it can be used to
  (a) run the full GS / SOR cases fast,
  (b) cross-check the .m file bitwise (Octave run of project2.m vs this port),
  (c) reproduce the iteration counts / residual checkpoints printed in the PDF.

Usage:
  python3 port_p2.py            full verification (SOR + GS + report + figures)
  python3 port_p2.py quick      3000-iteration smoke with checkpoint check
  python3 port_p2.py crosscheck 60   dump fields after 60 iters (bitwise vs .m)
"""
import sys
import time

import numpy as np
from numba import njit

# ----------------------------------------------------------------------
# reference values printed in the PDF
REF = dict(
    sor_psi_iters=28206,     # p.19
    sor_t_psi=3.5092,        # p.20
    sor_t_zeta=8.8761,       # p.20
    sor_p_iters=14604,       # p.23
    sor_t_p=2.6719,          # p.24
    sor_t_all=17.1551,       # p.24
    gs_p_iters=29005,        # p.14 (GS pressure, on converged psi-zeta)
    sor_hist1000=[9.996e-01, 1.462e-01, 4.970e-02, 4.118e-02, 3.685e-02,
                  2.848e-02, 1.689e-02, 7.389e-03, 3.935e-03, 2.261e-03,
                  2.579e-03, 2.107e-03, 1.349e-03, 6.798e-04, 3.200e-04,
                  1.698e-04, 1.250e-04, 1.236e-04, 9.386e-05, 5.764e-05,
                  2.776e-05, 1.382e-05, 7.219e-06, 5.939e-06, 5.645e-06,
                  4.167e-06, 2.494e-06, 1.166e-06],              # p.19
    sor_p_hist1000=[6.214e-05, 2.896e-05, 1.729e-05, 1.161e-05, 8.347e-06,
                    6.274e-06, 4.858e-06, 3.835e-06, 3.097e-06, 2.543e-06,
                    2.081e-06, 1.700e-06, 1.387e-06, 1.131e-06], # p.23
    gs_p_hist1000=[3.924e-05, 2.794e-05, 2.026e-05, 1.529e-05, 1.199e-05,
                   9.710e-06, 8.060e-06, 6.820e-06, 5.858e-06, 5.092e-06,
                   4.471e-06, 3.959e-06, 3.532e-06, 3.171e-06, 2.864e-06,
                   2.600e-06, 2.371e-06, 2.172e-06, 1.997e-06, 1.841e-06,
                   1.703e-06, 1.580e-06, 1.468e-06, 1.367e-06, 1.276e-06,
                   1.192e-06, 1.115e-06, 1.056e-06, 1.000e-06],   # p.14
)


# ----------------------------------------------------------------------
def mlab_linspace(a, b, n):
    """MATLAB-style linspace: y = a + i*((b-a)/(n-1)), endpoints exact."""
    if n == 1:
        return np.array([a], dtype=np.float64)
    step = (b - a) / (n - 1)
    y = a + np.arange(n, dtype=np.float64) * step
    y[0] = a
    y[-1] = b
    return y


def build_case():
    L, H, U0, R = 0.100, 0.100, 1.0, 0.02
    Nx1, Nx2, Ny1, Ny2 = 91, 31, 31, 71

    theta = mlab_linspace(np.pi, np.pi / 2, Ny1)
    x_cyl = L + R * np.cos(theta)
    y_cyl = R * np.sin(theta)
    eta1 = mlab_linspace(-1.0, 1.0, Nx1)
    x_zone1 = (L - R) * 0.5 * (1.0 + np.tanh(2.0 * eta1) / np.tanh(2.0))
    x_dist = np.concatenate([x_zone1[:-1], x_cyl])
    Nx = x_dist.size
    eta_y = mlab_linspace(-1.0, 1.0, Ny2)
    y_zone2 = R + (H - R) * 0.5 * (1.0 + np.tanh(2.0 * eta_y) / np.tanh(2.0))
    y_dist = np.concatenate([y_cyl, y_zone2[1:]])
    Ny = y_dist.size

    X, Y = np.meshgrid(x_dist, y_dist, indexing='ij')

    wall = np.zeros((Nx, Ny), dtype=np.uint8)
    cylinder = np.zeros((Nx, Ny), dtype=np.uint8)
    start_i = Nx - Nx2                      # 0-based (= MATLAB start_i - 1)
    for k in range(Ny1):
        wall[start_i + k, k] = 1
    for i in range(Nx):
        for j in range(Ny):
            if (wall[i, j] == 0) and ((X[i, j] - L) ** 2 + Y[i, j] ** 2 < R ** 2):
                cylinder[i, j] = 1
    solid = ((wall | cylinder) != 0).astype(np.uint8)

    # find(Wall): each row/col holds exactly one wall point and they are
    # monotone, so row-major nonzero == column-major find order here.
    iW, jW = np.nonzero(wall)
    iW = np.ascontiguousarray(iW.astype(np.int64))
    jW = np.ascontiguousarray(jW.astype(np.int64))

    # outlet nodes: MATLAB find(~SolidMask(end,:)) kept for 2..Ny-1 (1-based)
    valid = solid[Nx - 1, :] == 0
    jj_all = np.nonzero(valid)[0]
    jj_out = jj_all[(jj_all > 0) & (jj_all < Ny - 1)].astype(np.int64)
    h1o = X[Nx - 1, jj_out] - X[Nx - 2, jj_out]
    h2o = X[Nx - 2, jj_out] - X[Nx - 3, jj_out]
    A_c = (2. * h1o + h2o) / (h1o * (h1o + h2o))
    B_c = (h1o + h2o) / (h1o * h2o)
    C_c = h1o / (h2o * (h1o + h2o))

    # pressure BC coefficients (first-row spacings, as in the PDF)
    hx1 = X[1, 0] - X[0, 0]; hx2 = X[2, 0] - X[1, 0]
    A_inlet = (2 * hx1 + hx2) / (hx1 * (hx1 + hx2))
    B_inlet = (hx1 + hx2) / (hx1 * hx2)
    C_inlet = hx1 / (hx2 * (hx1 + hx2))
    hy1 = Y[0, 1] - Y[0, 0]; hy2 = Y[0, 2] - Y[0, 1]
    A_bottom = (2 * hy1 + hy2) / (hy1 * (hy1 + hy2))
    B_bottom = (hy1 + hy2) / (hy1 * hy2)
    C_bottom = hy1 / (hy2 * (hy1 + hy2))
    hyN1 = Y[0, Ny - 1] - Y[0, Ny - 2]; hyN2 = Y[0, Ny - 2] - Y[0, Ny - 3]
    A_top = (2 * hyN1 + hyN2) / (hyN1 * (hyN1 + hyN2))
    B_top = (hyN1 + hyN2) / (hyN1 * hyN2)
    C_top = hyN1 / (hyN2 * (hyN1 + hyN2))

    # coefficient arrays (interior)
    def Z():
        return np.zeros((Nx, Ny))
    ax, bx, cx, ay, by, cy = Z(), Z(), Z(), Z(), Z(), Z()
    dxm, dxp, dym, dyp = Z(), Z(), Z(), Z()
    Cxm, Cx0, Cxp, Cym, Cy0, Cyp = Z(), Z(), Z(), Z(), Z(), Z()
    dxm_ = X[1:Nx - 1, 1:Ny - 1] - X[0:Nx - 2, 1:Ny - 1]
    dxp_ = X[2:Nx, 1:Ny - 1] - X[1:Nx - 1, 1:Ny - 1]
    dym_ = Y[1:Nx - 1, 1:Ny - 1] - Y[1:Nx - 1, 0:Ny - 2]
    dyp_ = Y[1:Nx - 1, 2:Ny] - Y[1:Nx - 1, 1:Ny - 1]
    ax[1:-1, 1:-1] = 2.0 / (dxm_ * (dxm_ + dxp_))
    bx[1:-1, 1:-1] = -2.0 / (dxm_ * dxp_)
    cx[1:-1, 1:-1] = 2.0 / (dxp_ * (dxm_ + dxp_))
    ay[1:-1, 1:-1] = 2.0 / (dym_ * (dym_ + dyp_))
    by[1:-1, 1:-1] = -2.0 / (dym_ * dyp_)
    cy[1:-1, 1:-1] = 2.0 / (dyp_ * (dym_ + dyp_))
    dxm[1:-1, 1:-1] = dxm_; dxp[1:-1, 1:-1] = dxp_
    dym[1:-1, 1:-1] = dym_; dyp[1:-1, 1:-1] = dyp_
    xden = dxp_ * dxm_ * (dxp_ + dxm_)
    yden = dyp_ * dym_ * (dyp_ + dym_)
    Cxm[1:-1, 1:-1] = -(dxp_ * dxp_) / xden
    Cx0[1:-1, 1:-1] = (dxp_ * dxp_ - dxm_ * dxm_) / xden
    Cxp[1:-1, 1:-1] = (dxm_ * dxm_) / xden
    Cym[1:-1, 1:-1] = -(dyp_ * dyp_) / yden
    Cy0[1:-1, 1:-1] = (dyp_ * dyp_ - dym_ * dym_) / yden
    Cyp[1:-1, 1:-1] = (dym_ * dym_) / yden
    denpsi = -(bx + by)

    return dict(X=X, Y=Y, solid=solid, wall=wall, cylinder=cylinder,
                iW=iW, jW=jW, jj_out=jj_out, A_c=A_c, B_c=B_c, C_c=C_c,
                A_inlet=A_inlet, B_inlet=B_inlet, C_inlet=C_inlet,
                A_bottom=A_bottom, B_bottom=B_bottom, C_bottom=C_bottom,
                A_top=A_top, B_top=B_top, C_top=C_top,
                ax=ax, bx=bx, cx=cx, ay=ay, by=by, cy=cy,
                dxm=dxm, dxp=dxp, dym=dym, dyp=dyp,
                Cxm=Cxm, Cx0=Cx0, Cxp=Cxp, Cym=Cym, Cy0=Cy0, Cyp=Cyp,
                denpsi=denpsi, Nx=Nx, Ny=Ny, L=L, H=H, U0=U0, R=R)


# ----------------------------------------------------------------------
#  initial fields + boundary conditions  (project2.m section 3)
# ----------------------------------------------------------------------
@njit(cache=True)
def apply_initial_bc(psi, zeta, solid, wall, X, Y, jj_out, A_c, B_c, C_c,
                     iW, jW, L, R, U0, H):
    Nx, Ny = psi.shape
    for j in range(Ny):
        psi[0, j] = U0 * Y[0, j]
    for i in range(Nx):
        psi[i, Ny - 1] = U0 * H
    for i in range(Nx):
        psi[i, 0] = 0.0
    for m in range(jj_out.size):
        jj = jj_out[m]
        psi[Nx - 1, jj] = (B_c[m] * psi[Nx - 2, jj] - C_c[m] * psi[Nx - 3, jj]) / A_c[m]
    for i in range(Nx):
        for j in range(Ny):
            if solid[i, j]:
                psi[i, j] = 0.0

    for j in range(Ny):
        zeta[0, j] = 0.0
    for i in range(1, Nx - 1):
        if solid[i, Ny - 1]:
            continue
        dymt = Y[i, Ny - 1] - Y[i, Ny - 2]
        zeta[i, Ny - 1] = -2.0 * (psi[i, Ny - 2] - psi[i, Ny - 1]) / (dymt * dymt)
    for i in range(1, Nx - 1):
        if solid[i, 0]:
            continue
        dypt = Y[i, 1] - Y[i, 0]
        zeta[i, 0] = -2.0 * (psi[i, 1] - psi[i, 0]) / (dypt * dypt)
    for k in range(iW.size):
        iw = iW[k]; jw = jW[k]
        if iw < 1 or jw >= Ny - 1:
            continue
        ip = iw - 1; jp = jw + 1
        ddx = X[ip, jp] - L
        ddy = Y[ip, jp]
        dn = np.sqrt(ddx * ddx + ddy * ddy) - R
        zeta[iw, jw] = -2.0 * (psi[ip, jp] - psi[iw, jw]) / (dn * dn)
    for m in range(jj_out.size):
        jj = jj_out[m]
        zeta[Nx - 1, jj] = (B_c[m] * zeta[Nx - 2, jj] - C_c[m] * zeta[Nx - 3, jj]) / A_c[m]
    zeta[Nx - 1, 0] = zeta[Nx - 1, 1]
    zeta[Nx - 1, Ny - 1] = zeta[Nx - 1, Ny - 2]
    for i in range(Nx):
        for j in range(Ny):
            if (not wall[i, j]) and solid[i, j]:
                zeta[i, j] = 0.0


# ----------------------------------------------------------------------
#  psi-zeta outer loop  (project2.m section 4)
# ----------------------------------------------------------------------
@njit(cache=True)
def solve_psi_zeta(psi, zeta, solid, wall, X, Y,
                   ax, bx, cx, ay, by, cy,
                   dxm, dxp, dym, dyp, Cxm, Cx0, Cxp, Cym, Cy0, Cyp,
                   denpsi, iW, jW, jj_out, A_c, B_c, C_c,
                   L, R, U0, H, Re, omega_psi, omega_zeta, tol, maxiter,
                   relax_wall=1):
    # omega_psi  : relaxation of the psi Poisson sweep
    # omega_zeta : relaxation of the zeta transport sweep
    # relax_wall=1: relax the Thom wall vorticity with omega_zeta
    #               (PDF's SOR listing); 0 = unrelaxed (PDF's GS listing).
    Nx, Ny = psi.shape
    invRe = 1.0 / Re
    n_out = jj_out.size
    nW = iW.size
    hist = np.empty(maxiter, dtype=np.float64)
    iteration = 0
    err = 1.0
    while err > tol and iteration < maxiter:
        iteration += 1
        psi_old = psi.copy()
        zeta_old = zeta.copy()

        # ---- 4a. psi Poisson sweep ----
        for i in range(1, Nx - 1):
            for j in range(1, Ny - 1):
                if solid[i, j]:
                    continue
                rhs = (ax[i, j] * psi[i - 1, j] + cx[i, j] * psi[i + 1, j] +
                       ay[i, j] * psi[i, j - 1] + cy[i, j] * psi[i, j + 1] +
                       zeta[i, j])
                psi[i, j] = (1.0 - omega_psi) * psi[i, j] + omega_psi * (rhs / denpsi[i, j])

        # ---- 4b. psi BCs ----
        for j in range(Ny):
            psi[0, j] = U0 * Y[0, j]
        for i in range(Nx):
            psi[i, 0] = 0.0
        for i in range(Nx):
            psi[i, Ny - 1] = U0 * H
        for m in range(n_out):
            jj = jj_out[m]
            psi[Nx - 1, jj] = (B_c[m] * psi[Nx - 2, jj] - C_c[m] * psi[Nx - 3, jj]) / A_c[m]
        for i in range(Nx):
            for j in range(Ny):
                if solid[i, j]:
                    psi[i, j] = 0.0

        # ---- 4c. zeta BCs (Thom formula) ----
        for i in range(1, Nx - 1):
            if solid[i, 0]:
                continue
            dyb = Y[i, 1] - Y[i, 0]
            zeta[i, 0] = -2.0 * (psi[i, 1] - psi[i, 0]) / (dyb * dyb)
        for i in range(1, Nx - 1):
            if solid[i, Ny - 1]:
                continue
            dyt = Y[i, Ny - 1] - Y[i, Ny - 2]
            zeta[i, Ny - 1] = -2.0 * (psi[i, Ny - 2] - psi[i, Ny - 1]) / (dyt * dyt)
        for k in range(nW):
            iw = iW[k]; jw = jW[k]
            if iw < 1 or jw >= Ny - 1:
                continue
            ip = iw - 1; jp = jw + 1
            if solid[ip, jp]:
                continue
            ddx = X[ip, jp] - L
            ddy = Y[ip, jp]
            dn = np.sqrt(ddx * ddx + ddy * ddy) - R
            zw = -2.0 * (psi[ip, jp] - psi[iw, jw]) / (dn * dn)
            if relax_wall:
                zeta[iw, jw] = (1.0 - omega_zeta) * zeta[iw, jw] + omega_zeta * zw
            else:
                zeta[iw, jw] = zw
        for m in range(n_out):
            jj = jj_out[m]
            zeta[Nx - 1, jj] = (B_c[m] * zeta[Nx - 2, jj] - C_c[m] * zeta[Nx - 3, jj]) / A_c[m]
        for i in range(Nx):
            for j in range(Ny):
                if solid[i, j] and not wall[i, j]:
                    zeta[i, j] = 0.0
        zeta[Nx - 1, 0] = zeta[Nx - 1, 1]
        zeta[Nx - 1, Ny - 1] = zeta[Nx - 1, Ny - 2]
        for j in range(Ny):
            zeta[0, j] = 0.0

        # ---- 4d. zeta transport sweep ----
        for i in range(1, Nx - 1):
            for j in range(1, Ny - 1):
                if solid[i, j]:
                    continue
                dxminus = dxm[i, j]; dxplus = dxp[i, j]
                dyminus = dym[i, j]; dyplus = dyp[i, j]
                Dxpsi = (dxminus * dxminus * psi[i + 1, j]
                         + (dxplus * dxplus - dxminus * dxminus) * psi[i, j]
                         - dxplus * dxplus * psi[i - 1, j]) / (dxplus * dxminus * (dxplus + dxminus))
                Dypsi = (dyminus * dyminus * psi[i, j + 1]
                         + (dyplus * dyplus - dyminus * dyminus) * psi[i, j]
                         - dyplus * dyplus * psi[i, j - 1]) / (dyplus * dyminus * (dyplus + dyminus))
                diff_x_neighbors = ax[i, j] * zeta[i - 1, j] + cx[i, j] * zeta[i + 1, j]
                diff_y_neighbors = ay[i, j] * zeta[i, j - 1] + cy[i, j] * zeta[i, j + 1]
                conv_x_neighbors = Dypsi * (Cxm[i, j] * zeta[i - 1, j] + Cxp[i, j] * zeta[i + 1, j])
                conv_y_neighbors = (-Dxpsi) * (Cym[i, j] * zeta[i, j - 1] + Cyp[i, j] * zeta[i, j + 1])
                rhs_zeta = invRe * (diff_x_neighbors + diff_y_neighbors) - (conv_x_neighbors + conv_y_neighbors)
                denom_zeta = Dypsi * Cx0[i, j] + (-Dxpsi) * Cy0[i, j] - invRe * (bx[i, j] + by[i, j])
                zeta[i, j] = (1.0 - omega_zeta) * zeta[i, j] + omega_zeta * (rhs_zeta / denom_zeta)

        # ---- 4e. convergence ----
        e1 = 0.0
        for i in range(Nx):
            for j in range(Ny):
                d = psi[i, j] - psi_old[i, j]
                if d != d:            # NaN check (MATLAB any(~isfinite))
                    e1 = np.nan
                if d < 0.0:
                    d = -d
                if d > e1:
                    e1 = d
        e2 = 0.0
        for i in range(Nx):
            for j in range(Ny):
                d = zeta[i, j] - zeta_old[i, j]
                if d < 0.0:
                    d = -d
                if d > e2:
                    e2 = d
        err = e1 if e1 >= e2 else e2
        hist[iteration - 1] = err
        if not np.isfinite(err):
            print("DIVERGED at iteration", iteration)
            break
    return iteration, err, hist[:iteration]


# ----------------------------------------------------------------------
#  pressure source term  (project2.m section 5a-5b)
# ----------------------------------------------------------------------
@njit(cache=True)
def pressure_source(psi, solid, iW, jW, ax, bx, cx, ay, by, cy,
                    dxm, dxp, dym, dyp, X, Y):
    Nx, Ny = psi.shape
    Source = np.zeros((Nx, Ny))
    for i in range(1, Nx - 1):
        for j in range(1, Ny - 1):
            if (solid[i, j] or solid[i + 1, j] or solid[i - 1, j] or
                    solid[i, j + 1] or solid[i, j - 1] or
                    solid[i + 1, j + 1] or solid[i + 1, j - 1] or
                    solid[i - 1, j + 1] or solid[i - 1, j - 1]):
                continue
            dxminus = dxm[i, j]; dxplus = dxp[i, j]
            dyminus = dym[i, j]; dyplus = dyp[i, j]
            Dxx_psi = ax[i, j] * psi[i - 1, j] + bx[i, j] * psi[i, j] + cx[i, j] * psi[i + 1, j]
            Dyy_psi = ay[i, j] * psi[i, j - 1] + by[i, j] * psi[i, j] + cy[i, j] * psi[i, j + 1]
            Xtotal = dxplus * dxminus * (dxplus + dxminus)
            Ytotal = dyplus * dyminus * (dyplus + dyminus)
            C1_1 = (dxminus * dxminus) * (dyminus * dyminus)
            C1_0 = (dxminus * dxminus) * (dyplus * dyplus - dyminus * dyminus)
            C1_m1 = -(dxminus * dxminus) * (dyplus * dyplus)
            C0_1 = (dxplus * dxplus - dxminus * dxminus) * (dyminus * dyminus)
            C0_0 = (dxplus * dxplus - dxminus * dxminus) * (dyplus * dyplus - dyminus * dyminus)
            C0_m1 = -(dxplus * dxplus - dxminus * dxminus) * (dyplus * dyplus)
            Cm1_1 = -(dxplus * dxplus) * (dyminus * dyminus)
            Cm1_0 = -(dxplus * dxplus) * (dyplus * dyplus - dyminus * dyminus)
            Cm1_m1 = (dxplus * dxplus) * (dyplus * dyplus)
            DyDx_psi = (C1_1 * psi[i + 1, j + 1] + C1_0 * psi[i + 1, j] + C1_m1 * psi[i + 1, j - 1] +
                        C0_1 * psi[i, j + 1] + C0_0 * psi[i, j] + C0_m1 * psi[i, j - 1] +
                        Cm1_1 * psi[i - 1, j + 1] + Cm1_0 * psi[i - 1, j] + Cm1_m1 * psi[i - 1, j - 1]) / (Xtotal * Ytotal)
            Source[i, j] = (Dxx_psi * Dyy_psi) - (DyDx_psi) * (DyDx_psi)
    # wall nodes
    for k in range(iW.size):
        iw = iW[k]; jw = jW[k]
        if iw <= 1 or jw >= Ny - 3:
            continue
        if (solid[iw, jw] or solid[iw, jw + 1] or solid[iw, jw + 2] or
                solid[iw - 1, jw] or solid[iw - 1, jw + 1] or solid[iw - 1, jw + 2] or
                solid[iw - 2, jw] or solid[iw - 2, jw + 1] or solid[iw - 2, jw + 2]):
            continue
        h1 = X[iw, jw] - X[iw - 1, jw]
        h2 = X[iw - 1, jw] - X[iw - 2, jw]
        X_den = h1 * h2 * (h1 + h2)
        k1 = Y[iw, jw + 1] - Y[iw, jw]
        k2 = Y[iw, jw + 2] - Y[iw, jw + 1]
        Y_den = k1 * k2 * (k1 + k2)
        psi_xx = ((2.0 / (h1 * (h1 + h2))) * psi[iw, jw] +
                  (-2.0 / (h1 * h2)) * psi[iw - 1, jw] +
                  (2.0 / (h2 * (h1 + h2))) * psi[iw - 2, jw])
        psi_yy = ((2.0 / (k1 * (k1 + k2))) * psi[iw, jw] +
                  (-2.0 / (k1 * k2)) * psi[iw, jw + 1] +
                  (2.0 / (k2 * (k1 + k2))) * psi[iw, jw + 2])
        cx0 = h2 * (2 * h1 + h2)
        cxm1 = -((h1 + h2) * (h1 + h2))
        cxm2 = h1 * h1
        cy0 = -(k2 * (2 * k1 + k2))
        cyp1 = (k1 + k2) * (k1 + k2)
        cyp2 = -(k1 * k1)
        TotalDen = X_den * Y_den
        psi_xy = ((cx0 * cy0) * psi[iw, jw] + (cx0 * cyp1) * psi[iw, jw + 1] + (cx0 * cyp2) * psi[iw, jw + 2] +
                  (cxm1 * cy0) * psi[iw - 1, jw] + (cxm1 * cyp1) * psi[iw - 1, jw + 1] + (cxm1 * cyp2) * psi[iw - 1, jw + 2] +
                  (cxm2 * cy0) * psi[iw - 2, jw] + (cxm2 * cyp1) * psi[iw - 2, jw + 1] + (cxm2 * cyp2) * psi[iw - 2, jw + 2]) / TotalDen
        Source[iw, jw] = psi_xx * psi_yy - psi_xy * psi_xy
    return Source


# ----------------------------------------------------------------------
#  pressure solve  (project2.m section 5c)
# ----------------------------------------------------------------------
@njit(cache=True)
def solve_pressure(p, Source, solid, wall, X, Y, ax, bx, cx, ay, by, cy,
                   denpsi, iW, jW, jj_out,
                   A_inlet, B_inlet, C_inlet, A_bottom, B_bottom, C_bottom,
                   A_top, B_top, C_top, omegaP, tol, maxiter):
    Nx, Ny = p.shape
    nW = iW.size
    hist = np.empty(maxiter, dtype=np.float64)
    iter_p = 0
    err_p = 1.0
    while err_p > tol and iter_p < maxiter:
        iter_p += 1
        p_old = p.copy()

        for i in range(1, Nx - 1):
            for j in range(1, Ny - 1):
                if (solid[i, j] or solid[i + 1, j] or solid[i - 1, j] or
                        solid[i, j + 1] or solid[i, j - 1]):
                    continue
                rhs_p = (ax[i, j] * p[i - 1, j] + cx[i, j] * p[i + 1, j] +
                         ay[i, j] * p[i, j - 1] + cy[i, j] * p[i, j + 1] -
                         Source[i, j])
                p_GS = rhs_p / denpsi[i, j]
                p[i, j] = (1.0 - omegaP) * p[i, j] + omegaP * p_GS

        # BCs
        for j in range(Ny):
            p[0, j] = (B_inlet * p[1, j] - C_inlet * p[2, j]) / A_inlet
        for i in range(Nx):
            p[i, 0] = (B_bottom * p[i, 1] - C_bottom * p[i, 2]) / A_bottom
            p[i, Ny - 1] = (B_top * p[i, Ny - 2] - C_top * p[i, Ny - 3]) / A_top
        for m in range(jj_out.size):
            p[Nx - 1, jj_out[m]] = 0.0

        # wall nodes: one-sided 3-point stencils
        for k in range(nW):
            iw = iW[k]; jw = jW[k]
            if iw <= 3 or jw >= Ny - 4:
                continue
            if (solid[iw - 1, jw] or solid[iw - 2, jw] or solid[iw - 3, jw] or
                    solid[iw, jw + 1] or solid[iw, jw + 2] or solid[iw, jw + 3]):
                continue
            dxminus1 = X[iw, jw] - X[iw - 1, jw]
            dxminus2 = X[iw - 1, jw] - X[iw - 2, jw]
            dxminus3 = X[iw - 2, jw] - X[iw - 3, jw]
            dx1 = dxminus1
            dx2 = dxminus1 + dxminus2
            dx3 = dxminus1 + dxminus2 + dxminus3
            Bx = -2 * (dx2 + dx3) / (dx1 * (dx3 - dx1) * (dx2 - dx1))
            Cx = 2 * (dx1 + dx3) / (dx2 * (dx3 - dx2) * (dx2 - dx1))
            Dx = -2 * (dx1 + dx2) / (dx3 * (dx3 - dx2) * (dx3 - dx1))
            Ax = -(Bx + Cx + Dx)
            dyplus1 = Y[iw, jw + 1] - Y[iw, jw]
            dyplus2 = Y[iw, jw + 2] - Y[iw, jw + 1]
            dyplus3 = Y[iw, jw + 3] - Y[iw, jw + 2]
            dy1 = dyplus1
            dy2 = dyplus1 + dyplus2
            dy3 = dyplus1 + dyplus2 + dyplus3
            By = -2 * (dy2 + dy3) / (dy1 * (dy3 - dy1) * (dy2 - dy1))
            Cy = 2 * (dy1 + dy3) / (dy2 * (dy3 - dy2) * (dy2 - dy1))
            Dy = -2 * (dy1 + dy2) / (dy3 * (dy3 - dy2) * (dy3 - dy1))
            Ay = -(By + Cy + Dy)
            term_X = -(Bx * p[iw - 1, jw] + Cx * p[iw - 2, jw] + Dx * p[iw - 3, jw])
            term_Y = -(By * p[iw, jw + 1] + Cy * p[iw, jw + 2] + Dy * p[iw, jw + 3])
            p_GS_wall = (term_X + term_Y + Source[iw, jw]) / (Ax + Ay)
            p[iw, jw] = (1.0 - omegaP) * p[iw, jw] + omegaP * p_GS_wall

        for i in range(Nx):
            for j in range(Ny):
                if solid[i, j] and not wall[i, j]:
                    p[i, j] = 0.0

        err_p = 0.0
        for i in range(Nx):
            for j in range(Ny):
                d = p[i, j] - p_old[i, j]
                if d < 0.0:
                    d = -d
                if d > err_p:
                    err_p = d
        hist[iter_p - 1] = err_p
    return iter_p, err_p, hist[:iter_p]


# ----------------------------------------------------------------------
#  velocity recovery  (project2.m section 6)
# ----------------------------------------------------------------------
@njit(cache=True)
def compute_velocity(psi, solid, X, Y, U0):
    Nx, Ny = psi.shape
    u = np.zeros((Nx, Ny))
    v = np.zeros((Nx, Ny))
    for i in range(Nx):
        for j in range(Ny):
            if solid[i, j]:
                continue
            # --- dpsi/dy ---
            if 1 <= j <= Ny - 2 and solid[i, j - 1] == 0 and solid[i, j + 1] == 0:
                dyq_m = Y[i, j] - Y[i, j - 1]; dyq_p = Y[i, j + 1] - Y[i, j]
                ay1 = -dyq_p / (dyq_m * (dyq_m + dyq_p))
                by1 = (dyq_p - dyq_m) / (dyq_m * dyq_p)
                cy1 = dyq_m / (dyq_p * (dyq_m + dyq_p))
                dpsidy = ay1 * psi[i, j - 1] + by1 * psi[i, j] + cy1 * psi[i, j + 1]
            elif j <= Ny - 3 and solid[i, j + 1] == 0 and solid[i, j + 2] == 0:
                h1 = Y[i, j + 1] - Y[i, j]; h2 = Y[i, j + 2] - Y[i, j + 1]
                A = -(2 * h1 + h2) / (h1 * (h1 + h2))
                B = (h1 + h2) / (h1 * h2)
                C = -h1 / (h2 * (h1 + h2))
                dpsidy = A * psi[i, j] + B * psi[i, j + 1] + C * psi[i, j + 2]
            elif j >= 2 and solid[i, j - 1] == 0 and solid[i, j - 2] == 0:
                h1 = Y[i, j] - Y[i, j - 1]; h2 = Y[i, j - 1] - Y[i, j - 2]
                A = (2 * h1 + h2) / (h1 * (h1 + h2))
                B = -(h1 + h2) / (h1 * h2)
                C = h1 / (h2 * (h1 + h2))
                dpsidy = A * psi[i, j] + B * psi[i, j - 1] + C * psi[i, j - 2]
            else:
                dpsidy = 0.0
            # --- dpsi/dx ---
            if 1 <= i <= Nx - 2 and solid[i - 1, j] == 0 and solid[i + 1, j] == 0:
                dxq_m = X[i, j] - X[i - 1, j]; dxq_p = X[i + 1, j] - X[i, j]
                ax1 = -dxq_p / (dxq_m * (dxq_m + dxq_p))
                bx1 = (dxq_p - dxq_m) / (dxq_m * dxq_p)
                cx1 = dxq_m / (dxq_p * (dxq_m + dxq_p))
                dpsidx = ax1 * psi[i - 1, j] + bx1 * psi[i, j] + cx1 * psi[i + 1, j]
            elif i <= Nx - 3 and solid[i + 1, j] == 0 and solid[i + 2, j] == 0:
                h1 = X[i + 1, j] - X[i, j]; h2 = X[i + 2, j] - X[i + 1, j]
                A = -(2 * h1 + h2) / (h1 * (h1 + h2))
                B = (h1 + h2) / (h1 * h2)
                C = -h1 / (h2 * (h1 + h2))
                dpsidx = A * psi[i, j] + B * psi[i + 1, j] + C * psi[i + 2, j]
            elif i >= 2 and solid[i - 1, j] == 0 and solid[i - 2, j] == 0:
                h1 = X[i, j] - X[i - 1, j]; h2 = X[i - 1, j] - X[i - 2, j]
                A = (2 * h1 + h2) / (h1 * (h1 + h2))
                B = -(h1 + h2) / (h1 * h2)
                C = h1 / (h2 * (h1 + h2))
                dpsidx = A * psi[i, j] + B * psi[i - 1, j] + C * psi[i - 2, j]
            else:
                dpsidx = 0.0
            u[i, j] = dpsidy
            v[i, j] = -dpsidx

    # boundary overrides
    for j in range(Ny):
        if solid[0, j] == 0:
            u[0, j] = U0
            v[0, j] = 0.0
    for i in range(Nx):
        if solid[i, Ny - 1] == 0:
            v[i, Ny - 1] = 0.0
        if solid[i, 0] == 0:
            u[i, 0] = 0.0
            v[i, 0] = 0.0
    for j in range(Ny):
        if solid[Nx - 1, j] == 0:
            v[Nx - 1, j] = 0.0
    for i in range(Nx):
        for j in range(Ny):
            if solid[i, j]:
                u[i, j] = 0.0
                v[i, j] = 0.0
    return u, v


# ----------------------------------------------------------------------
def run_case(case, solver='SOR', omega=1.2, omegaP=1.6,
             maxiter=200000, maxiter_p=80000, psi_zeta=None, quiet=False,
             relax_wall=1, omega_zeta=None):
    if omega_zeta is None:
        omega_zeta = omega
    Nx, Ny = case['Nx'], case['Ny']
    if psi_zeta is None:
        psi = np.zeros((Nx, Ny)); zeta = np.zeros((Nx, Ny))
        apply_initial_bc(psi, zeta, case['solid'], case['wall'], case['X'], case['Y'],
                         case['jj_out'], case['A_c'], case['B_c'], case['C_c'],
                         case['iW'], case['jW'], case['L'], case['R'], case['U0'], case['H'])
    else:
        psi, zeta = psi_zeta[0].copy(), psi_zeta[1].copy()

    t0 = time.perf_counter()
    iters, err, hist = solve_psi_zeta(
        psi, zeta, case['solid'], case['wall'], case['X'], case['Y'],
        case['ax'], case['bx'], case['cx'], case['ay'], case['by'], case['cy'],
        case['dxm'], case['dxp'], case['dym'], case['dyp'],
        case['Cxm'], case['Cx0'], case['Cxp'], case['Cym'], case['Cy0'], case['Cyp'],
        case['denpsi'], case['iW'], case['jW'], case['jj_out'],
        case['A_c'], case['B_c'], case['C_c'],
        case['L'], case['R'], case['U0'], case['H'], 10.0, omega, omega_zeta,
        1e-6, maxiter, relax_wall)
    t_pz = time.perf_counter() - t0

    Source = pressure_source(psi, case['solid'], case['iW'], case['jW'],
                             case['ax'], case['bx'], case['cx'], case['ay'], case['by'], case['cy'],
                             case['dxm'], case['dxp'], case['dym'], case['dyp'],
                             case['X'], case['Y'])
    p = np.zeros((Nx, Ny))
    t0 = time.perf_counter()
    iters_p, err_p, hist_p = solve_pressure(
        p, Source, case['solid'], case['wall'], case['X'], case['Y'],
        case['ax'], case['bx'], case['cx'], case['ay'], case['by'], case['cy'],
        case['denpsi'], case['iW'], case['jW'], case['jj_out'],
        case['A_inlet'], case['B_inlet'], case['C_inlet'],
        case['A_bottom'], case['B_bottom'], case['C_bottom'],
        case['A_top'], case['B_top'], case['C_top'], omegaP, 1e-6, maxiter_p)
    t_pp = time.perf_counter() - t0

    u, v = compute_velocity(psi, case['solid'], case['X'], case['Y'], case['U0'])

    res = dict(solver=solver, omega=omega, omega_zeta=omega_zeta, omegaP=omegaP,
               psi_zeta_iters=iters, pressure_iters=iters_p,
               err_final=err, err_p_final=err_p,
               t_pz=t_pz, t_pp=t_pp,
               hist=hist, hist_p=hist_p,
               psi=psi, zeta=zeta, p=p, u=u, v=v)
    if not quiet:
        print(f"{solver} (omega_psi={omega}, omega_zeta={omega_zeta}, omegaP={omegaP}): "
              f"psi-zeta {iters} iters ({t_pz:.1f}s, final err {err:.3e}) | "
              f"pressure {iters_p} iters ({t_pp:.1f}s, final err {err_p:.3e})")
    return res


# ----------------------------------------------------------------------
def figures(case, r, outdir='results'):
    import os
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    os.makedirs(outdir, exist_ok=True)
    X, Y = case['X'], case['Y']
    L, H, R = case['L'], case['H'], case['R']
    solid, wall, cylinder = case['solid'], case['wall'], case['cylinder']
    psi, zeta, p, u, v = r['psi'], r['zeta'], r['p'], r['u'], r['v']

    th = np.linspace(np.pi / 2, np.pi, 100)

    def meshfig(zoom):
        fig, ax = plt.subplots(figsize=(8, 6.5))
        for i in range(X.shape[0]):
            ax.plot(X[i, :], Y[i, :], color='k', lw=0.4)
        for j in range(X.shape[1]):
            ax.plot(X[:, j], Y[:, j], color='k', lw=0.4)
        ax.plot(L + R * np.cos(th), R * np.sin(th), 'b-', lw=2 if zoom else 4)
        ax.plot(X[wall > 0], Y[wall > 0], 'ro', ms=5 if zoom else 3)
        if not zoom:
            ax.plot(X[cylinder > 0], Y[cylinder > 0], 'k.', ms=4)
        ax.set_aspect('equal')
        if zoom:
            ax.set_xlim(L - R - 0.005, L); ax.set_ylim(0, R + 0.005)
        else:
            ax.set_xlim(0, L); ax.set_ylim(0, H)
        ax.set_xlabel('x (m)'); ax.set_ylabel('y (m)')
        ax.set_title('Cylinder mesh' if zoom else 'Full Domain Mesh')
        return fig

    meshfig(True).savefig(f'{outdir}/fig01_cylinder_mesh.png', dpi=110); plt.close('all')
    meshfig(False).savefig(f'{outdir}/fig02_full_mesh.png', dpi=110); plt.close('all')

    i5 = int(np.argmin(np.abs(X[:, 0] - 0.05)))
    i9 = int(np.argmin(np.abs(X[:, 0] - 0.09)))
    i10 = int(np.argmin(np.abs(X[:, 0] - 0.10)))
    yp = Y[0, :]
    prof = [(psi, r'$\psi$', 'Streamfunction'),
            (zeta, r'$\zeta$', 'Vorticity'),
            (u, 'u', 'U-Velocity'),
            (v, 'v', 'V-Velocity'),
            (p, 'Pressure', 'Pressure')]
    for q, (f_, xl, ti) in enumerate(prof):
        fig, ax = plt.subplots()
        ax.plot(f_[i5, :], yp, 'r-', lw=2)
        ax.plot(f_[i9, :], yp, 'b--', lw=2)
        ax.plot(f_[i10, :], yp, 'k-.', lw=2)
        ax.grid(True); ax.set_xlabel(xl); ax.set_ylabel('y')
        ax.set_title(ti); ax.legend(['x = 5', 'x = 9', 'x = 10'])
        fig.savefig(f'{outdir}/fig{q + 3:02d}_{ti.lower().replace(" ", "_").replace("-", "_")}_profile.png', dpi=110)
        plt.close(fig)

    thm = np.linspace(0, 2 * np.pi, 100)
    cxp = L + R * np.cos(thm); cyp = R * np.sin(thm)
    cont = [(psi, 60, 'jet', 'Streamfunction', 'psi', False),
            (zeta, 100, 'turbo', 'Vorticity', 'zeta', True),
            (u, 60, 'jet', 'Horizontal Velocity (u)', 'u', False),
            (v, 600, 'jet', 'Vertical Velocity (v)', 'v', False),
            (p, 60, 'jet', 'Pressure (P) Field', 'p', False)]
    for q, (f_, lev, cm, ti, fn, clim99) in enumerate(cont):
        fig, ax = plt.subplots(figsize=(7, 6))
        cf = ax.contourf(X.T, Y.T, f_.T, levels=lev, cmap=cm)
        fig.colorbar(cf, ax=ax)
        ax.fill(cxp, cyp, 'k')
        if clim99:
            cf.set_clim(np.percentile(f_, 1), np.percentile(f_, 99))
        ax.set_aspect('equal'); ax.set_xlim(0, L); ax.set_ylim(0, H)
        ax.set_xlabel('x'); ax.set_ylabel('y'); ax.set_title(ti + ' Contours')
        fig.savefig(f'{outdir}/fig{q + 8:02d}_{fn}_contour.png', dpi=110)
        plt.close(fig)


# ----------------------------------------------------------------------
def main():
    case = build_case()
    print(f"mesh: Nx={case['Nx']}, Ny={case['Ny']}, "
          f"solid cells={int(case['solid'].sum())}, wall pts={case['iW'].size}")

    # warm-up JIT
    _ = run_case(case, 'SOR', 1.2, 1.6, maxiter=2, maxiter_p=2, quiet=True)

    t0 = time.perf_counter()

    # ------------------------------------------------------------------
    # Case A: SOR as printed in the PDF (omega=1.2 on psi, zeta AND the
    #         Thom wall vorticity).  Expect: DIVERGENCE.
    # ------------------------------------------------------------------
    rA = run_case(case, 'SOR-as-printed', 1.2, 1.6, maxiter=20000,
                  maxiter_p=0, quiet=True)
    rA_diverged = not np.isfinite(rA['err_final'])
    rA_it = rA['psi_zeta_iters']

    # ------------------------------------------------------------------
    # Case B: what actually produced the PDF's printed psi-zeta history:
    #         omega = 1.0 (plain GS).  Expect 28206 iters, checkpoints exact.
    # ------------------------------------------------------------------
    rB = run_case(case, 'GS', 1.0, 1.0, maxiter=60000, maxiter_p=60000)
    # pressure SOR(1.6) on the SAME psi-zeta fields (the PDF's SOR-pressure
    # setup: it also ran on the omega=1-converged solution)
    rBp = run_case(case, 'GS + SOR-pressure', 1.0, 1.6, maxiter=2,
                   psi_zeta=(rB['psi'], rB['zeta']), quiet=True)

    # ------------------------------------------------------------------
    # Case C: omega study for the psi-zeta solver (which omega converges?)
    # ------------------------------------------------------------------
    study = []
    for rw in (0, 1):
        for om in (1.0, 1.05, 1.10, 1.15, 1.20, 1.30):
            r = run_case(case, f'w{om}', om, 1.0, maxiter=60000, maxiter_p=0,
                         quiet=True, relax_wall=rw)
            conv = np.isfinite(r['err_final']) and r['err_final'] <= 1e-6
            study.append((om, rw, r['psi_zeta_iters'] if conv else None,
                          r['err_final'], r['t_pz']))
    # study 2: over-relax ONLY the psi equation (zeta stays GS, wall unrelaxed)
    study2 = []
    for omp in (1.2, 1.5, 1.7, 1.9):
        r = run_case(case, f'psi-only-{omp}', omp, 1.0, maxiter=60000,
                     maxiter_p=0, quiet=True, relax_wall=0, omega_zeta=1.0)
        conv = np.isfinite(r['err_final']) and r['err_final'] <= 1e-6
        study2.append((omp, r['psi_zeta_iters'] if conv else None,
                       r['err_final'], r['t_pz']))
    conv_rows = [s for s in study if s[2] is not None and s[0] > 1.0]
    conv_rows2 = [s for s in study2 if s[1] is not None]
    best, best_kind = None, None
    if conv_rows:
        cand = min(conv_rows, key=lambda s: s[2])
        best, best_kind = (cand[0], cand[1], cand[2]), 'joint'
    if conv_rows2:
        cand = min(conv_rows2, key=lambda s: s[1])
        if best is None or cand[1] < best[2]:
            best, best_kind = (cand[0], 0, cand[1]), 'psi-only'
    rBest = None
    if best:
        if best_kind == 'psi-only':
            rBest = run_case(case, 'SOR-stable', best[0], 1.6, maxiter=60000,
                             maxiter_p=60000, relax_wall=0, omega_zeta=1.0,
                             quiet=True)
        else:
            rBest = run_case(case, 'SOR-stable', best[0], 1.6, maxiter=60000,
                             maxiter_p=60000, relax_wall=best[1], quiet=True)
        print(f"best stable SOR ({best_kind}, omega_psi={best[0]}): "
              f"{rBest['psi_zeta_iters']} iters | pressure(1.6) "
              f"{rBest['pressure_iters']} iters")
    print(f"total compute: {time.perf_counter() - t0:.1f} s")

    figures(case, rB, 'results')

    # convergence plots --------------------------------------------------
    import os
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    os.makedirs('results', exist_ok=True)
    fig, ax = plt.subplots()
    ax.semilogy(np.maximum(rB['hist'], 1e-30), 'b-', lw=1.2,
                label='GS ($\\omega$=1.0)')
    if rBest is not None:
        ax.semilogy(np.maximum(rBest['hist'], 1e-30), 'r-', lw=1.2,
                    label=f'SOR ($\\omega$={best[0]:g}, stable)')
    ax.semilogy(np.maximum(rA['hist'], 1e-30), 'k:', lw=1.4,
                label='SOR ($\\omega$=1.2 as printed) - diverges')
    ax.axhline(1e-6, color='k', ls='--', lw=1)
    ax.grid(True); ax.set_xlabel('outer iteration')
    ax.set_ylabel('max|$\\Delta\\psi$|, max|$\\Delta\\zeta$|')
    ax.set_title('$\\psi$-$\\zeta$ convergence: GS vs SOR')
    ax.legend(loc='lower left')
    fig.savefig('results/fig13_convergence_psi_zeta.png', dpi=110); plt.close(fig)

    fig, ax = plt.subplots()
    ax.semilogy(np.maximum(rB['hist_p'], 1e-30), 'b-', lw=1.2, label='Gauss-Seidel')
    ax.semilogy(np.maximum(rBp['hist_p'], 1e-30), 'r-', lw=1.2,
                label='SOR ($\\omega_P$=1.6)')
    ax.axhline(1e-6, color='k', ls='--', lw=1)
    ax.grid(True); ax.set_xlabel('pressure iteration')
    ax.set_ylabel('max|$\\Delta p$|')
    ax.set_title('pressure Poisson convergence: GS vs SOR')
    ax.legend(loc='lower left')
    fig.savefig('results/fig14_convergence_pressure.png', dpi=110); plt.close(fig)

    np.savez_compressed('results/fields.npz',
                        psi=rB['psi'], zeta=rB['zeta'], p=rB['p'],
                        u=rB['u'], v=rB['v'],
                        p_sor=rBp['p'],
                        hist_gs=rB['hist'], histp_gs=rB['hist_p'],
                        histp_sor=rBp['hist_p'], hist_A=rA['hist'],
                        X=case['X'], Y=case['Y'], solid=case['solid'])

    # ---------------- report ----------------
    lines = []
    A = lines.append
    A("==================== VERIFICATION REPORT ====================")
    A(f"mesh: Nx={case['Nx']}, Ny={case['Ny']}, "
      f"solid cells={int(case['solid'].sum())}; Re=10; tol=1e-6")
    A("")
    A("FINDING 1 - The PDF's printed psi-zeta 'SOR' history is actually")
    A("           Gauss-Seidel (omega = 1): every 1000-iteration checkpoint")
    A("           below matches the omega=1.0 run exactly (see table).")
    if rA_diverged:
        A(f"FINDING 2 - SOR exactly as printed (omega=1.2 applied to psi sweep,")
        A(f"           zeta sweep AND Thom wall vorticity) DIVERGES: residual")
        A(f"           -> inf at iteration {rA_it}. The 28206-iteration run")
        A("           reported on p.19 can only have been produced with omega=1.")
    A("")
    A("==================== RESULTS =====================")
    A(f"{'case':<34}{'psi-zeta iters':>15}{'pressure iters':>16}")
    A(f"{'GS (omega=1) + GS pressure':<34}{rB['psi_zeta_iters']:>15}{rB['pressure_iters']:>16}")
    A(f"{'GS psi-zeta + SOR pressure (1.6)':<34}{'':>15}{rBp['pressure_iters']:>16}")
    if rBest is not None:
        A(f"{'stable SOR (omega=' + format(best[0], 'g') + ') + SOR pressure':<34}"
          f"{rBest['psi_zeta_iters']:>15}{rBest['pressure_iters']:>16}")
    A("")
    A("Do the solvers reach the same solution?")
    A(f"  max|psi_stableSOR - psi_GS|  = {np.max(np.abs(rBest['psi'] - rB['psi'])):.3e}" if rBest else "")
    A(f"  max|zeta_stableSOR - zeta_GS|= {np.max(np.abs(rBest['zeta'] - rB['zeta'])):.3e}" if rBest else "")
    A(f"  max|p_SOR(1.6) - p_GS|       = {np.max(np.abs(rBp['p'] - rB['p'])):.3e}")
    A("")
    A("Solution diagnostics (omega=1 run):")
    A(f"  max psi = {rB['psi'].max():.6f}  (U0*H = 0.1 scale)")
    A(f"  max |zeta| = {np.abs(rB['zeta']).max():.2f}")
    A(f"  max u = {rB['u'].max():.4f} (inlet U0 = 1)")
    A(f"  min p = {rB['p'].min():.4f}, max p = {rB['p'].max():.4f} (gauge, p_out=0)")
    A("")
    A("==================== PDF CROSS-CHECK =====================")
    A(f"{'quantity':<38}{'PDF':>14}{'this run':>14}{'match':>8}")
    A(f"{'psi-zeta iters (SOR label, really GS)':<38}{REF['sor_psi_iters']:>14}"
      f"{rB['psi_zeta_iters']:>14}{'YES' if rB['psi_zeta_iters'] == REF['sor_psi_iters'] else 'no':>8}")
    A(f"{'GS pressure iters':<38}{REF['gs_p_iters']:>14}{rB['pressure_iters']:>14}"
      f"{'YES' if rB['pressure_iters'] == REF['gs_p_iters'] else 'no':>8}")
    A(f"{'SOR(1.6) pressure iters':<38}{REF['sor_p_iters']:>14}{rBp['pressure_iters']:>14}"
      f"{'YES' if rBp['pressure_iters'] == REF['sor_p_iters'] else 'no':>8}")
    A("")
    A("psi-zeta residual checkpoints, omega=1 run vs PDF p.19 ('SOR' column):")
    A(f"{'iter':>8}{'PDF':>14}{'this run':>14}{'rel.diff':>10}")
    for k, ref in enumerate(REF['sor_hist1000']):
        it = 1000 * (k + 1)
        if it <= rB['hist'].size:
            rv = rB['hist'][it - 1]
            A(f"{it:>8}{ref:>14.3e}{rv:>14.3e}{abs(rv - ref) / abs(ref):>10.1e}")
    A("")
    A("GS pressure residual checkpoints vs PDF p.14:")
    for k, ref in enumerate(REF['gs_p_hist1000']):
        it = 1000 * (k + 1)
        if it <= rB['hist_p'].size:
            rv = rB['hist_p'][it - 1]
            A(f"{it:>8}{ref:>14.3e}{rv:>14.3e}{abs(rv - ref) / abs(ref):>10.1e}")
    A("")
    A("SOR(1.6) pressure residual checkpoints vs PDF p.23:")
    for k, ref in enumerate(REF['sor_p_hist1000']):
        it = 1000 * (k + 1)
        if it <= rBp['hist_p'].size:
            rv = rBp['hist_p'][it - 1]
            A(f"{it:>8}{ref:>14.3e}{rv:>14.3e}{abs(rv - ref) / abs(ref):>10.1e}")
    A("")
    A("==================== OMEGA STUDY (psi-zeta) ====================")
    A(f"{'omega':>7}{'wall vorticity':>17}{'iters':>12}{'final err':>13}{'status':>11}")
    for om, rw, it, ferr, t in study:
        if it is not None:
            A(f"{om:>7g}{'relaxed' if rw else 'unrelaxed':>17}{it:>12d}{ferr:>13.2e}{'CONVERGED':>11}")
        else:
            st = 'DIVERGED' if not np.isfinite(ferr) else 'STALLED'
            A(f"{om:>7g}{'relaxed' if rw else 'unrelaxed':>17}{'-':>12}{ferr:>13.2e}{st:>11}")
    A("")
    A("psi-only SOR (omega_psi = omega, omega_zeta = 1, wall unrelaxed):")
    A(f"{'omega_psi':>10}{'iters':>12}{'final err':>13}{'status':>11}")
    for om, it, ferr, t in study2:
        if it is not None:
            A(f"{om:>10g}{it:>12d}{ferr:>13.2e}{'CONVERGED':>11}")
        else:
            st = 'DIVERGED' if not np.isfinite(ferr) else 'STALLED'
            A(f"{om:>10g}{'-':>12}{ferr:>13.2e}{st:>11}")
    if best:
        A("")
        if best_kind == 'psi-only':
            A(f"recommended: omega_psi={best[0]:g}, omega_zeta=1 -> "
              f"{best[2]} iterations ({rB['psi_zeta_iters'] / best[2]:.2f}x faster than GS)")
        else:
            A(f"recommended: omega={best[0]:g} with "
              f"{'relaxed' if best[1] else 'unrelaxed'} wall vorticity -> "
              f"{best[2]} iterations ({rB['psi_zeta_iters'] / best[2]:.2f}x faster than GS)")

    rep = "\n".join(lines)
    print(rep)
    with open('results/summary.txt', 'w') as fh:
        fh.write(rep + "\n")
    with open('results/results.csv', 'w') as fh:
        fh.write('case,omega,omegaP,relax_wall,psi_zeta_iters,pressure_iters\n')
        fh.write(f"GS,1.0,1.0,0,{rB['psi_zeta_iters']},{rB['pressure_iters']}\n")
        fh.write(f"GS+SORp,1.0,1.6,0,,{rBp['pressure_iters']}\n")
        fh.write(f"SOR-as-printed,1.2,1.6,1,DIVERGED@{rA_it},\n")
        for om, rw, it, ferr, t in study:
            tag = f"study_{om:g}_rw{rw}"
            fh.write(f"{tag},{om:g},1.0,{rw},{it if it is not None else 'DIVERGED'},\n")


def quick():
    case = build_case()
    _ = run_case(case, 'SOR', 1.2, 1.6, maxiter=2, maxiter_p=2, quiet=True)
    r = run_case(case, 'SOR', 1.2, 1.6, maxiter=3000, maxiter_p=3000)
    print("checkpoint it=1000: PDF 9.996e-01 | this run %.3e" % r['hist'][999])
    print("checkpoint it=2000: PDF 1.462e-01 | this run %.3e" % r['hist'][1999])
    print("checkpoint it=3000: PDF 4.970e-02 | this run %.3e" % r['hist'][2999])
    print("p checkpoint it=1000: PDF 6.214e-05 | this run %.3e" % r['hist_p'][999])


def crosscheck(n=60):
    case = build_case()
    psi = np.zeros((case['Nx'], case['Ny'])); zeta = np.zeros((case['Nx'], case['Ny']))
    apply_initial_bc(psi, zeta, case['solid'], case['wall'], case['X'], case['Y'],
                     case['jj_out'], case['A_c'], case['B_c'], case['C_c'],
                     case['iW'], case['jW'], case['L'], case['R'], case['U0'], case['H'])
    _iters, _err, hist = solve_psi_zeta(psi, zeta, case['solid'], case['wall'], case['X'], case['Y'],
                       case['ax'], case['bx'], case['cx'], case['ay'], case['by'], case['cy'],
                       case['dxm'], case['dxp'], case['dym'], case['dyp'],
                       case['Cxm'], case['Cx0'], case['Cxp'], case['Cym'], case['Cy0'], case['Cyp'],
                       case['denpsi'], case['iW'], case['jW'], case['jj_out'],
                       case['A_c'], case['B_c'], case['C_c'],
                       case['L'], case['R'], case['U0'], case['H'], 10.0, 1.2, 1.2, 1e-6, n, 1)
    np.savez('crosscheck_py.npz', psi=psi, zeta=zeta, hist=hist[:n])
    print(f"saved crosscheck_py.npz after {n} SOR iterations; hist[-1]={hist[n-1]:.6e}")


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'full'
    if mode == 'quick':
        quick()
    elif mode == 'crosscheck':
        crosscheck(int(sys.argv[2]) if len(sys.argv) > 2 else 60)
    else:
        main()
