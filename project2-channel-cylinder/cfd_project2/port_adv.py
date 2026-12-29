#!/usr/bin/env python3
"""
port_adv.py -- SLOR, ADI (Peaceman-Rachford) and geometric multigrid for
CFD Project 2 (steady 2-D channel flow past a cylinder, psi-zeta form).

Solves EXACTLY the same discrete problems as the original project code
(port_p2.py / project2.m, verified against the PDF):

  (A) psi-zeta outer system:  laplacian(psi) = -zeta  (per outer iter)
                               u*zeta_x + v*zeta_y = (1/Re) laplacian(zeta)
      -> psi-equation solved by:  point GS (original) | SLOR | ADI | MG
         zeta equation + Thom wall vorticity: unchanged (point updates)

  (B) pressure Poisson:  laplacian(p) = S(psi), same unknown set as the
      original (interior fluid nodes NOT adjacent to solids, plus the
      cylinder wall nodes with their one-sided 3-point stencils)
      -> point GS/SOR (original) | SLOR | ADI | MG

Algorithms
  SLOR   : successive line over-relaxation - tridiagonal (Thomas) solves
           along grid lines, x-lines / y-lines / alternating (x+y).
  ADI    : Peaceman-Rachford alternating direction implicit -
           (H+rho)p* = f-(V-rho)p^n ; (V+rho)p^{n+1} = f-(H-rho)p*
           with a geometric cycle of acceleration parameters rho_k.
           (Each half-sweep is a line solve -> the "SLOR+ADI" connection.)
  MG     : geometric multigrid, V(nu1,nu2) cycles, rediscretization on
           semi-coarsened (every-2nd-point) levels of the stretched grid,
           full-weighting restriction = transpose of bilinear prolongation,
           alternating line-GS smoother (SLOR with omega=1), coarsest
           level solved by repeated line sweeps.

All solvers converge to the SAME discrete solution (verified against the
GS reference); only the iteration count differs.
"""
import time

import numpy as np
from numba import njit

import port_p2 as P2

# ======================================================================
#  small helpers
# ======================================================================

@njit(cache=True)
def thomas(sub, dia, sup, rhs, x, n):
    """Thomas algorithm; sub[0] unused; solves in-place-ish."""
    for i in range(1, n):
        w = sub[i] / dia[i - 1]
        dia[i] -= w * sup[i - 1]
        rhs[i] -= w * rhs[i - 1]
    x[n - 1] = rhs[n - 1] / dia[n - 1]
    for i in range(n - 2, -1, -1):
        x[i] = (rhs[i] - sup[i] * x[i + 1]) / dia[i]


@njit(cache=True)
def maxabs_diff(a, b):
    m = 0.0
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            d = a[i, j] - b[i, j]
            if d != d:
                return d
            if d < 0.0:
                d = -d
            if d > m:
                m = d
    return m


# ======================================================================
#  psi-zeta building blocks (arithmetic copied verbatim from port_p2)
# ======================================================================

@njit(cache=True)
def psi_point_sweep(psi, zeta, solid, ax, bx, cx, ay, by, cy, denpsi, omega):
    Nx, Ny = psi.shape
    for i in range(1, Nx - 1):
        for j in range(1, Ny - 1):
            if solid[i, j]:
                continue
            rhs = (ax[i, j] * psi[i - 1, j] + cx[i, j] * psi[i + 1, j] +
                   ay[i, j] * psi[i, j - 1] + cy[i, j] * psi[i, j + 1] +
                   zeta[i, j])
            psi[i, j] = (1.0 - omega) * psi[i, j] + omega * (rhs / denpsi[i, j])


@njit(cache=True)
def psi_apply_bcs(psi, solid, Y, jj_out, A_c, B_c, C_c, U0, H):
    Nx, Ny = psi.shape
    for j in range(Ny):
        psi[0, j] = U0 * Y[0, j]
    for i in range(Nx):
        psi[i, 0] = 0.0
    for i in range(Nx):
        psi[i, Ny - 1] = U0 * H
    for m in range(jj_out.size):
        jj = jj_out[m]
        psi[Nx - 1, jj] = (B_c[m] * psi[Nx - 2, jj] - C_c[m] * psi[Nx - 3, jj]) / A_c[m]
    for i in range(Nx):
        for j in range(Ny):
            if solid[i, j]:
                psi[i, j] = 0.0


@njit(cache=True)
def zeta_apply_bcs(zeta, psi, solid, wall, X, Y, iW, jW, jj_out,
                   A_c, B_c, C_c, L, R):
    Nx, Ny = psi.shape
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
    for k in range(iW.size):
        iw = iW[k]; jw = jW[k]
        if iw < 1 or jw >= Ny - 1:
            continue
        ip = iw - 1; jp = jw + 1
        if solid[ip, jp]:
            continue
        ddx = X[ip, jp] - L
        ddy = Y[ip, jp]
        dn = np.sqrt(ddx * ddx + ddy * ddy) - R
        zeta[iw, jw] = -2.0 * (psi[ip, jp] - psi[iw, jw]) / (dn * dn)
    for m in range(jj_out.size):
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


@njit(cache=True)
def zeta_sweep(zeta, psi, solid, ax, bx, cx, ay, by, cy,
               dxm, dxp, dym, dyp, Cxm, Cx0, Cxp, Cym, Cy0, Cyp, Re):
    Nx, Ny = psi.shape
    invRe = 1.0 / Re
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
            zeta[i, j] = rhs_zeta / denom_zeta


# ======================================================================
#  line solvers (SLOR / ADI building blocks)
# ======================================================================

@njit(cache=True)
def line_sweep_generic(u, f, solid, ax, bx, cx, ay, by, cy, omega, direction):
    """One line-SOR sweep of  A u = f  (A = 5-point Laplacian coefficients)
    over interior fluid nodes (segments broken by solid = Dirichlet).
    direction 0: x-lines (tridiagonal in i) ; 1: y-lines."""
    Nx, Ny = u.shape
    if direction == 0:
        for j in range(1, Ny - 1):
            i = 1
            while i < Nx - 1:
                if solid[i, j]:
                    i += 1
                    continue
                k0 = i
                while i < Nx - 1 and solid[i, j] == 0:
                    i += 1
                k1 = i - 1
                n = k1 - k0 + 1
                sub = np.empty(n); dia = np.empty(n); sup = np.empty(n)
                rhs = np.empty(n); x = np.empty(n)
                for k in range(n):
                    kk = k0 + k
                    sub[k] = ax[kk, j]; dia[k] = bx[kk, j] + by[kk, j]; sup[k] = cx[kk, j]
                    r = f[kk, j] - (ay[kk, j] * u[kk, j - 1] + cy[kk, j] * u[kk, j + 1])
                    if k == 0 and k0 > 0:
                        r -= ax[kk, j] * u[k0 - 1, j]
                    if k == n - 1 and k1 < Nx - 1:
                        r -= cx[kk, j] * u[k1 + 1, j]
                    rhs[k] = r
                thomas(sub, dia, sup, rhs, x, n)
                for k in range(n):
                    kk = k0 + k
                    u[kk, j] = (1.0 - omega) * u[kk, j] + omega * x[k]
    else:
        for i in range(1, Nx - 1):
            j = 1
            while j < Ny - 1:
                if solid[i, j]:
                    j += 1
                    continue
                k0 = j
                while j < Ny - 1 and solid[i, j] == 0:
                    j += 1
                k1 = j - 1
                n = k1 - k0 + 1
                sub = np.empty(n); dia = np.empty(n); sup = np.empty(n)
                rhs = np.empty(n); x = np.empty(n)
                for k in range(n):
                    kk = k0 + k
                    sub[k] = ay[i, kk]; dia[k] = by[i, kk] + bx[i, kk]; sup[k] = cy[i, kk]
                    r = f[i, kk] - (ax[i, kk] * u[i - 1, kk] + cx[i, kk] * u[i + 1, kk])
                    if k == 0 and k0 > 0:
                        r -= ay[i, kk] * u[i, k0 - 1]
                    if k == n - 1 and k1 < Ny - 1:
                        r -= cy[i, kk] * u[i, k1 + 1]
                    rhs[k] = r
                thomas(sub, dia, sup, rhs, x, n)
                for k in range(n):
                    kk = k0 + k
                    u[i, kk] = (1.0 - omega) * u[i, kk] + omega * x[k]


@njit(cache=True)
def adi_half_generic(u, usrc, f, solid, ax, bx, cx, ay, by, cy, rho, direction):
    """One Peaceman-Rachford half-sweep on  A u = f  (A = H + V, neg-definite).
    direction 0 (x-sweep): (H - rho I)u* = f - (V + rho I)u^n  (tridiag in i)
    direction 1 (y-sweep): symmetric.
    The explicit terms are read from the SNAPSHOT usrc (= u before the half);
    results REPLACE u (no omega).  Cascading inside a half-sweep would break
    the PR contraction property, hence the snapshot."""
    Nx, Ny = u.shape
    if direction == 0:
        for j in range(1, Ny - 1):
            i = 1
            while i < Nx - 1:
                if solid[i, j]:
                    i += 1
                    continue
                k0 = i
                while i < Nx - 1 and solid[i, j] == 0:
                    i += 1
                k1 = i - 1
                n = k1 - k0 + 1
                sub = np.empty(n); dia = np.empty(n); sup = np.empty(n)
                rhs = np.empty(n); x = np.empty(n)
                for k in range(n):
                    kk = k0 + k
                    sub[k] = ax[kk, j]; dia[k] = bx[kk, j] - rho; sup[k] = cx[kk, j]
                    r = (f[kk, j] - (ay[kk, j] * usrc[kk, j - 1] + by[kk, j] * usrc[kk, j]
                                     + cy[kk, j] * usrc[kk, j + 1]) - rho * usrc[kk, j])
                    if k == 0 and k0 > 0:
                        r -= ax[kk, j] * usrc[k0 - 1, j]
                    if k == n - 1 and k1 < Nx - 1:
                        r -= cx[kk, j] * usrc[k1 + 1, j]
                    rhs[k] = r
                thomas(sub, dia, sup, rhs, x, n)
                for k in range(n):
                    u[k0 + k, j] = x[k]
    else:
        for i in range(1, Nx - 1):
            j = 1
            while j < Ny - 1:
                if solid[i, j]:
                    j += 1
                    continue
                k0 = j
                while j < Ny - 1 and solid[i, j] == 0:
                    j += 1
                k1 = j - 1
                n = k1 - k0 + 1
                sub = np.empty(n); dia = np.empty(n); sup = np.empty(n)
                rhs = np.empty(n); x = np.empty(n)
                for k in range(n):
                    kk = k0 + k
                    sub[k] = ay[i, kk]; dia[k] = by[i, kk] - rho; sup[k] = cy[i, kk]
                    r = (f[i, kk] - (ax[i, kk] * usrc[i - 1, kk] + bx[i, kk] * usrc[i, kk]
                                     + cx[i, kk] * usrc[i + 1, kk]) - rho * usrc[i, kk])
                    if k == 0 and k0 > 0:
                        r -= ay[i, kk] * usrc[i, k0 - 1]
                    if k == n - 1 and k1 < Ny - 1:
                        r -= cy[i, kk] * usrc[i, k1 + 1]
                    rhs[k] = r
                thomas(sub, dia, sup, rhs, x, n)
                for k in range(n):
                    u[i, k0 + k] = x[k]


@njit(cache=True)
def line_sweep_active(p, S, active1, ax, bx, cx, ay, by, cy, omega, direction):
    """Line-SOR sweep for the PRESSURE problem: unknowns = active1 nodes
    (interior fluid nodes with no solid 4-neighbour), exactly the set the
    original code updates in its main loop.  Skip-layer / solid / outlet
    nodes hold their (Dirichlet) values and act as segment anchors."""
    Nx, Ny = p.shape
    if direction == 0:
        for j in range(1, Ny - 1):
            i = 1
            while i < Nx - 1:
                if active1[i, j] == 0:
                    i += 1
                    continue
                k0 = i
                while i < Nx - 1 and active1[i, j] == 1:
                    i += 1
                k1 = i - 1
                n = k1 - k0 + 1
                sub = np.empty(n); dia = np.empty(n); sup = np.empty(n)
                rhs = np.empty(n); x = np.empty(n)
                for k in range(n):
                    kk = k0 + k
                    sub[k] = ax[kk, j]; dia[k] = bx[kk, j] + by[kk, j]; sup[k] = cx[kk, j]
                    r = S[kk, j] - (ay[kk, j] * p[kk, j - 1] + cy[kk, j] * p[kk, j + 1])
                    if k == 0 and k0 > 0:
                        r -= ax[kk, j] * p[k0 - 1, j]
                    if k == n - 1 and k1 < Nx - 1:
                        r -= cx[kk, j] * p[k1 + 1, j]
                    rhs[k] = r
                thomas(sub, dia, sup, rhs, x, n)
                for k in range(n):
                    kk = k0 + k
                    p[kk, j] = (1.0 - omega) * p[kk, j] + omega * x[k]
    else:
        for i in range(1, Nx - 1):
            j = 1
            while j < Ny - 1:
                if active1[i, j] == 0:
                    j += 1
                    continue
                k0 = j
                while j < Ny - 1 and active1[i, j] == 1:
                    j += 1
                k1 = j - 1
                n = k1 - k0 + 1
                sub = np.empty(n); dia = np.empty(n); sup = np.empty(n)
                rhs = np.empty(n); x = np.empty(n)
                for k in range(n):
                    kk = k0 + k
                    sub[k] = ay[i, kk]; dia[k] = by[i, kk] + bx[i, kk]; sup[k] = cy[i, kk]
                    r = S[i, kk] - (ax[i, kk] * p[i - 1, kk] + cx[i, kk] * p[i + 1, kk])
                    if k == 0 and k0 > 0:
                        r -= ay[i, kk] * p[i, k0 - 1]
                    if k == n - 1 and k1 < Ny - 1:
                        r -= cy[i, kk] * p[i, k1 + 1]
                    rhs[k] = r
                thomas(sub, dia, sup, rhs, x, n)
                for k in range(n):
                    kk = k0 + k
                    p[i, kk] = (1.0 - omega) * p[i, kk] + omega * x[k]


@njit(cache=True)
def adi_half_active(p, psrc, S, active1, ax, bx, cx, ay, by, cy, rho, direction):
    """PR ADI half-sweep for the PRESSURE problem (active1 unknowns,
    snapshot psrc for the explicit terms)."""
    Nx, Ny = p.shape
    if direction == 0:
        for j in range(1, Ny - 1):
            i = 1
            while i < Nx - 1:
                if active1[i, j] == 0:
                    i += 1
                    continue
                k0 = i
                while i < Nx - 1 and active1[i, j] == 1:
                    i += 1
                k1 = i - 1
                n = k1 - k0 + 1
                sub = np.empty(n); dia = np.empty(n); sup = np.empty(n)
                rhs = np.empty(n); x = np.empty(n)
                for k in range(n):
                    kk = k0 + k
                    sub[k] = ax[kk, j]; dia[k] = bx[kk, j] - rho; sup[k] = cx[kk, j]
                    r = (S[kk, j] - (ay[kk, j] * psrc[kk, j - 1] + by[kk, j] * psrc[kk, j]
                                     + cy[kk, j] * psrc[kk, j + 1]) - rho * psrc[kk, j])
                    if k == 0 and k0 > 0:
                        r -= ax[kk, j] * psrc[k0 - 1, j]
                    if k == n - 1 and k1 < Nx - 1:
                        r -= cx[kk, j] * psrc[k1 + 1, j]
                    rhs[k] = r
                thomas(sub, dia, sup, rhs, x, n)
                for k in range(n):
                    p[k0 + k, j] = x[k]
    else:
        for i in range(1, Nx - 1):
            j = 1
            while j < Ny - 1:
                if active1[i, j] == 0:
                    j += 1
                    continue
                k0 = j
                while j < Ny - 1 and active1[i, j] == 1:
                    j += 1
                k1 = j - 1
                n = k1 - k0 + 1
                sub = np.empty(n); dia = np.empty(n); sup = np.empty(n)
                rhs = np.empty(n); x = np.empty(n)
                for k in range(n):
                    kk = k0 + k
                    sub[k] = ay[i, kk]; dia[k] = by[i, kk] - rho; sup[k] = cy[i, kk]
                    r = (S[i, kk] - (ax[i, kk] * psrc[i - 1, kk] + bx[i, kk] * psrc[i, kk]
                                     + cx[i, kk] * psrc[i + 1, kk]) - rho * psrc[i, kk])
                    if k == 0 and k0 > 0:
                        r -= ay[i, kk] * psrc[i, k0 - 1]
                    if k == n - 1 and k1 < Ny - 1:
                        r -= cy[i, kk] * psrc[i, k1 + 1]
                    rhs[k] = r
                thomas(sub, dia, sup, rhs, x, n)
                for k in range(n):
                    p[i, k0 + k] = x[k]


@njit(cache=True)
def pressure_point_sweep(p, S, active1, ax, bx, cx, ay, by, cy, denpsi, omega):
    """Point SOR sweep over active1 (mirrors the original main loop)."""
    Nx, Ny = p.shape
    for i in range(1, Nx - 1):
        for j in range(1, Ny - 1):
            if active1[i, j] == 0:
                continue
            rhs = (ax[i, j] * p[i - 1, j] + cx[i, j] * p[i + 1, j] +
                   ay[i, j] * p[i, j - 1] + cy[i, j] * p[i, j + 1] - S[i, j])
            p_GS = rhs / denpsi[i, j]
            p[i, j] = (1.0 - omega) * p[i, j] + omega * p_GS


# ======================================================================
#  pressure BCs / wall stencils (mirror the original code exactly)
# ======================================================================

@njit(cache=True)
def pressure_apply_bcs(p, solid, jj_out,
                       A_in, B_in, C_in, A_bo, B_bo, C_bo, A_to, B_to, C_to):
    Nx, Ny = p.shape
    for j in range(Ny):
        p[0, j] = (B_in * p[1, j] - C_in * p[2, j]) / A_in
    for i in range(Nx):
        p[i, 0] = (B_bo * p[i, 1] - C_bo * p[i, 2]) / A_bo
        p[i, Ny - 1] = (B_to * p[i, Ny - 2] - C_to * p[i, Ny - 3]) / A_to
    for m in range(jj_out.size):
        p[Nx - 1, jj_out[m]] = 0.0


@njit(cache=True)
def pressure_apply_bcs_damped(p, theta, solid, jj_out,
                              A_in, B_in, C_in, A_bo, B_bo, C_bo, A_to, B_to, C_to):
    """Neumann/outlet BC update with damping theta (theta=1 -> original).
    The one-sided formulas have gain |B/A|+|C/A| ~ 1.67 on the finest part
    of the grid; damping keeps the boundary feedback stable for the
    stronger line/ADI/MG interior updates.  Same fixed point as theta=1."""
    Nx, Ny = p.shape
    for j in range(Ny):
        pn = (B_in * p[1, j] - C_in * p[2, j]) / A_in
        p[0, j] = (1.0 - theta) * p[0, j] + theta * pn
    for i in range(Nx):
        pn = (B_bo * p[i, 1] - C_bo * p[i, 2]) / A_bo
        p[i, 0] = (1.0 - theta) * p[i, 0] + theta * pn
        pn = (B_to * p[i, Ny - 2] - C_to * p[i, Ny - 3]) / A_to
        p[i, Ny - 1] = (1.0 - theta) * p[i, Ny - 1] + theta * pn
    for m in range(jj_out.size):
        p[Nx - 1, jj_out[m]] = 0.0


@njit(cache=True)
def psi_apply_bcs_damped(u, theta, solid, Y, jj_out, A_c, B_c, C_c, U0, H):
    """psi BCs with damped outlet extrapolation (theta=1 -> original)."""
    Nx, Ny = u.shape
    for j in range(Ny):
        u[0, j] = U0 * Y[0, j]
    for i in range(Nx):
        u[i, 0] = 0.0
    for i in range(Nx):
        u[i, Ny - 1] = U0 * H
    for m in range(jj_out.size):
        jj = jj_out[m]
        pn = (B_c[m] * u[Nx - 2, jj] - C_c[m] * u[Nx - 3, jj]) / A_c[m]
        u[Nx - 1, jj] = (1.0 - theta) * u[Nx - 1, jj] + theta * pn
    for i in range(Nx):
        for j in range(Ny):
            if solid[i, j]:
                u[i, j] = 0.0


@njit(cache=True)
def apply_neumann_level(p, A_in, B_in, C_in, A_bo, B_bo, C_bo, A_to, B_to, C_to):
    """Homogeneous Neumann BC update on a multigrid level (e-problem too)."""
    Nx, Ny = p.shape
    for j in range(Ny):
        p[0, j] = (B_in * p[1, j] - C_in * p[2, j]) / A_in
    for i in range(Nx):
        p[i, 0] = (B_bo * p[i, 1] - C_bo * p[i, 2]) / A_bo
        p[i, Ny - 1] = (B_to * p[i, Ny - 2] - C_to * p[i, Ny - 3]) / A_to


@njit(cache=True)
def outlet_extrapolate(u, jj_out, A_o, B_o, C_o):
    """Zero-second-derivative outlet update on a multigrid level (the
    homogeneous version of the psi/zeta outlet BC; keeps e consistent so
    the coarse correction near the outlet is right)."""
    Nx = u.shape[0]
    for m in range(jj_out.size):
        j = jj_out[m]
        u[Nx - 1, j] = (B_o * u[Nx - 2, j] - C_o * u[Nx - 3, j]) / A_o


@njit(cache=True)
def wall_update(p, S, wI, wJ, wBx, wCx, wDx, wAx, wBy, wCy, wDy, wAy):
    for k in range(wI.size):
        iw = wI[k]; jw = wJ[k]
        term_X = -(wBx[k] * p[iw - 1, jw] + wCx[k] * p[iw - 2, jw] + wDx[k] * p[iw - 3, jw])
        term_Y = -(wBy[k] * p[iw, jw + 1] + wCy[k] * p[iw, jw + 2] + wDy[k] * p[iw, jw + 3])
        p[iw, jw] = (term_X + term_Y + S[iw, jw]) / (wAx[k] + wAy[k])


@njit(cache=True)
def zero_non_wall_solid(p, solid, wall):
    Nx, Ny = p.shape
    for i in range(Nx):
        for j in range(Ny):
            if solid[i, j] and not wall[i, j]:
                p[i, j] = 0.0


# ======================================================================
#  multigrid kernels
# ======================================================================

@njit(cache=True)
def residual_generic(r, u, f, solid, ax, bx, cx, ay, by, cy):
    Nx, Ny = u.shape
    for i in range(Nx):
        for j in range(Ny):
            r[i, j] = 0.0
    for i in range(1, Nx - 1):
        for j in range(1, Ny - 1):
            if solid[i, j]:
                continue
            r[i, j] = f[i, j] - (ax[i, j] * u[i - 1, j] + bx[i, j] * u[i, j] +
                                 cx[i, j] * u[i + 1, j] + ay[i, j] * u[i, j - 1] +
                                 by[i, j] * u[i, j] + cy[i, j] * u[i, j + 1])


@njit(cache=True)
def residual_active(r, p, S, active1, ax, bx, cx, ay, by, cy):
    Nx, Ny = p.shape
    for i in range(Nx):
        for j in range(Ny):
            r[i, j] = 0.0
    for i in range(1, Nx - 1):
        for j in range(1, Ny - 1):
            if active1[i, j] == 0:
                continue
            r[i, j] = S[i, j] - (ax[i, j] * p[i - 1, j] + bx[i, j] * p[i, j] +
                                 cx[i, j] * p[i + 1, j] + ay[i, j] * p[i, j - 1] +
                                 by[i, j] * p[i, j] + cy[i, j] * p[i, j + 1])


@njit(cache=True)
def restrict_pt(rf, rc):
    """Standard full weighting (= P^T / 4 in 2D) with UNIFORM weights -
    kept for reference/testing on uniform grids."""
    Nxc, Nyc = rc.shape
    for ci in range(1, Nxc - 1):
        for cj in range(1, Nyc - 1):
            fi = 2 * ci; fj = 2 * cj
            s = rf[fi, fj]
            s += 0.5 * (rf[fi - 1, fj] + rf[fi + 1, fj] + rf[fi, fj - 1] + rf[fi, fj + 1])
            s += 0.25 * (rf[fi - 1, fj - 1] + rf[fi + 1, fj - 1] +
                         rf[fi - 1, fj + 1] + rf[fi + 1, fj + 1])
            rc[ci, cj] = 0.25 * s


@njit(cache=True)
def prolong_add_w(uf, ec, valid, mci, mwx0, mwx1, mcj, mwy0, mwy1):
    """uf += distance-weighted bilinear interpolation of ec (tensor-product
    grid: weights depend on the i and j indices only).  Correct treatment
    of strongly stretched (tanh) grids where fine odd nodes are NOT midway
    between coarse nodes."""
    Nxf, Nyf = uf.shape
    for i in range(1, Nxf - 1):
        if valid[i, 0] == 0 and valid[i, 1] == 0 and valid[i, Nyf - 2] == 0:
            continue
        ci = mci[i]; wx0 = mwx0[i]; wx1 = mwx1[i]
        # guard: never read ec[ci+1, ..] when wx1 == 0 (ci may be the last
        # coarse column; an out-of-bounds read * 0 can still yield NaN)
        ci1 = ci + 1 if wx1 != 0.0 else ci
        for j in range(1, Nyf - 1):
            if valid[i, j] == 0:
                continue
            cj = mcj[j]; wy0 = mwy0[j]; wy1 = mwy1[j]
            cj1 = cj + 1 if wy1 != 0.0 else cj
            uf[i, j] += (wx0 * wy0 * ec[ci, cj] + wx0 * wy1 * ec[ci, cj1] +
                         wx1 * wy0 * ec[ci1, cj] + wx1 * wy1 * ec[ci1, cj1])


@njit(cache=True)
def restrict_pt_w(rf, rc, mci, mwx0, mwx1, mcj, mwy0, mwy1):
    """Transpose of the weighted prolongation, scaled by 1/4 for use with a
    rediscretized coarse operator (row sums ~ 4 before scaling)."""
    Nxc, Nyc = rc.shape
    for ci in range(1, Nxc - 1):
        for cj in range(1, Nyc - 1):
            s = 0.0
            # fine nodes that map onto coarse (ci,cj):
            # i = 2ci (weight 1), 2ci-1 (weight wx1), 2ci+1 (weight wx0)
            for di in range(-1, 2):
                fi = 2 * ci + di
                if fi < 1:
                    continue
                mfi = mci[fi]
                if mfi == ci:
                    wx = mwx1[fi] if di == -1 else (1.0 if di == 0 else mwx0[fi])
                elif mfi + 1 == ci:
                    wx = mwx1[fi]
                else:
                    continue
                if wx == 0.0:
                    continue
                for dj in range(-1, 2):
                    fj = 2 * cj + dj
                    if fj < 1:
                        continue
                    mfj = mcj[fj]
                    if mfj == cj:
                        wy = mwy1[fj] if dj == -1 else (1.0 if dj == 0 else mwy0[fj])
                    elif mfj + 1 == cj:
                        wy = mwy1[fj]
                    else:
                        continue
                    if wy == 0.0:
                        continue
                    s += wx * wy * rf[fi, fj]
            rc[ci, cj] = 0.25 * s


@njit(cache=True)
def prolong_add(uf, ec, valid):
    """uf += bilinear interpolation of ec, at valid fine nodes only."""
    Nxf, Nyf = uf.shape
    for i in range(1, Nxf - 1):
        if valid[i, 0] == 0 and valid[i, 1] == 0 and valid[i, Nyf - 2] == 0:
            continue
        if i % 2 == 0:
            ci = i // 2; wx0 = 1.0; wx1 = 0.0
        else:
            ci = (i - 1) // 2; wx0 = 0.5; wx1 = 0.5
        for j in range(1, Nyf - 1):
            if valid[i, j] == 0:
                continue
            if j % 2 == 0:
                cj = j // 2; wy0 = 1.0; wy1 = 0.0
            else:
                cj = (j - 1) // 2; wy0 = 0.5; wy1 = 0.5
            # guard out-of-bounds reads where the matching weight is zero
            ci1 = ci + 1 if wx1 != 0.0 else ci
            cj1 = cj + 1 if wy1 != 0.0 else cj
            uf[i, j] += (wx0 * wy0 * ec[ci, cj] + wx0 * wy1 * ec[ci, cj1] +
                         wx1 * wy0 * ec[ci1, cj] + wx1 * wy1 * ec[ci1, cj1])


# ======================================================================
#  level construction
# ======================================================================

def make_level(X, Y, solid):
    """Coefficients + BC data for one grid level (rediscretized)."""
    Nx, Ny = X.shape
    z = np.zeros((Nx, Ny))
    ax, bx, cx, ay, by, cy = z.copy(), z.copy(), z.copy(), z.copy(), z.copy(), z.copy()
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
    hx1 = X[1, 0] - X[0, 0]; hx2 = X[2, 0] - X[1, 0]
    A_in = (2 * hx1 + hx2) / (hx1 * (hx1 + hx2))
    B_in = (hx1 + hx2) / (hx1 * hx2)
    C_in = hx1 / (hx2 * (hx1 + hx2))
    hy1 = Y[0, 1] - Y[0, 0]; hy2 = Y[0, 2] - Y[0, 1]
    A_bo = (2 * hy1 + hy2) / (hy1 * (hy1 + hy2))
    B_bo = (hy1 + hy2) / (hy1 * hy2)
    C_bo = hy1 / (hy2 * (hy1 + hy2))
    hyN1 = Y[0, Ny - 1] - Y[0, Ny - 2]; hyN2 = Y[0, Ny - 2] - Y[0, Ny - 3]
    A_to = (2 * hyN1 + hyN2) / (hyN1 * (hyN1 + hyN2))
    B_to = (hyN1 + hyN2) / (hyN1 * hyN2)
    C_to = hyN1 / (hyN2 * (hyN1 + hyN2))
    # outlet (zero second-derivative extrapolation) coefficients + fluid cols
    hx1o = X[Nx - 1, 0] - X[Nx - 2, 0]; hx2o = X[Nx - 2, 0] - X[Nx - 3, 0]
    A_ou = (2 * hx1o + hx2o) / (hx1o * (hx1o + hx2o))
    B_ou = (hx1o + hx2o) / (hx1o * hx2o)
    C_ou = hx1o / (hx2o * (hx1o + hx2o))
    jf = np.where(solid[Nx - 1, :] == 0)[0]
    jj_out = jf[(jf > 0) & (jf < Ny - 1)]   # original interior-columns rule
    return dict(X=X, Y=Y, solid=solid, ax=ax, bx=bx, cx=cx, ay=ay, by=by, cy=cy,
                A_in=A_in, B_in=B_in, C_in=C_in, A_bo=A_bo, B_bo=B_bo, C_bo=C_bo,
                A_to=A_to, B_to=B_to, C_to=C_to,
                A_ou=A_ou, B_ou=B_ou, C_ou=C_ou, jj_out=jj_out, Nx=Nx, Ny=Ny)


def or_restrict(solid):
    Nx, Ny = solid.shape
    nx, ny = (Nx + 1) // 2, (Ny + 1) // 2
    out = np.zeros((nx, ny), dtype=np.uint8)
    for i in range(nx):
        i2 = min(2 * i + 1, Nx - 1)
        for j in range(ny):
            j2 = min(2 * j + 1, Ny - 1)
            out[i, j] = (solid[2 * i, 2 * j] | solid[i2, 2 * j] |
                         solid[2 * i, j2] | solid[i2, j2])
    return out


def build_maps(Xf, Yf, Xc, Yc):
    """Tensor-product distance-weighted prolongation maps fine -> coarse."""
    Nxf = Xf.shape[0]; Nyf = Yf.shape[1]
    xf = Xf[:, 0]; xc = Xc[:, 0]; yf = Yf[0, :]; yc = Yc[0, :]
    mci = np.zeros(Nxf, dtype=np.int64); mwx0 = np.zeros(Nxf); mwx1 = np.zeros(Nxf)
    mcj = np.zeros(Nyf, dtype=np.int64); mwy0 = np.zeros(Nyf); mwy1 = np.zeros(Nyf)
    for i in range(Nxf):
        if i % 2 == 0:
            mci[i] = i // 2; mwx0[i] = 1.0; mwx1[i] = 0.0
        elif (i - 1) // 2 + 1 >= len(xc):
            mci[i] = len(xc) - 1; mwx0[i] = 1.0; mwx1[i] = 0.0  # boundary, unused
        else:
            c = (i - 1) // 2
            mci[i] = c
            w0 = (xc[c + 1] - xf[i]) / (xc[c + 1] - xc[c])
            mwx0[i] = w0; mwx1[i] = 1.0 - w0
    for j in range(Nyf):
        if j % 2 == 0:
            mcj[j] = j // 2; mwy0[j] = 1.0; mwy1[j] = 0.0
        elif (j - 1) // 2 + 1 >= len(yc):
            mcj[j] = len(yc) - 1; mwy0[j] = 1.0; mwy1[j] = 0.0  # boundary, unused
        else:
            c = (j - 1) // 2
            mcj[j] = c
            w0 = (yc[c + 1] - yf[j]) / (yc[c + 1] - yc[c])
            mwy0[j] = w0; mwy1[j] = 1.0 - w0
    return mci, mwx0, mwx1, mcj, mwy0, mwy1


def active_mask(solid):
    """Pressure-like unknown set on any level: interior fluid nodes with no
    solid 4-neighbour (mirrors the fine-level skip-layer rule)."""
    Nx, Ny = solid.shape
    a = np.zeros((Nx, Ny), dtype=np.uint8)
    for i in range(1, Nx - 1):
        for j in range(1, Ny - 1):
            if (solid[i, j] or solid[i + 1, j] or solid[i - 1, j] or
                    solid[i, j + 1] or solid[i, j - 1]):
                continue
            a[i, j] = 1
    return a


def build_levels(case):
    """Semi-coarsened levels of the stretched grid (every 2nd point), with
    distance-weighted transfer maps and per-level pressure active masks."""
    X = case['X']; Y = case['Y']; solid = case['solid']
    levels = []
    while True:
        lv = make_level(X, Y, solid)
        lv['active'] = active_mask(solid)
        levels.append(lv)
        Nx, Ny = X.shape
        if Nx <= 9 or Ny <= 9:
            break
        Xc = X[::2, ::2].copy(); Yc = Y[::2, ::2].copy(); sc = or_restrict(solid)
        lv['maps'] = build_maps(X, Y, Xc, Yc)
        X, Y, solid = Xc, Yc, sc
    levels[-1]['maps'] = None
    return levels


def build_pressure_sets(case):
    """active1 set + precomputed wall stencils (mirror the original guards)."""
    solid, wall, X, Y = case['solid'], case['wall'], case['X'], case['Y']
    Nx, Ny = solid.shape
    active1 = np.zeros((Nx, Ny), dtype=np.uint8)
    for i in range(1, Nx - 1):
        for j in range(1, Ny - 1):
            if (solid[i, j] or solid[i + 1, j] or solid[i - 1, j] or
                    solid[i, j + 1] or solid[i, j - 1]):
                continue
            active1[i, j] = 1
    wI, wJ, wBx, wCx, wDx, wAx, wBy, wCy, wDy, wAy = [], [], [], [], [], [], [], [], [], []
    iW, jW = case['iW'], case['jW']
    for k in range(iW.size):
        iw = int(iW[k]); jw = int(jW[k])
        if iw <= 3 or jw >= Ny - 4:
            continue
        if (solid[iw - 1, jw] or solid[iw - 2, jw] or solid[iw - 3, jw] or
                solid[iw, jw + 1] or solid[iw, jw + 2] or solid[iw, jw + 3]):
            continue
        dxm1 = X[iw, jw] - X[iw - 1, jw]
        dxm2 = X[iw - 1, jw] - X[iw - 2, jw]
        dxm3 = X[iw - 2, jw] - X[iw - 3, jw]
        dx1 = dxm1; dx2 = dxm1 + dxm2; dx3 = dxm1 + dxm2 + dxm3
        Bx = -2 * (dx2 + dx3) / (dx1 * (dx3 - dx1) * (dx2 - dx1))
        Cx = 2 * (dx1 + dx3) / (dx2 * (dx3 - dx2) * (dx2 - dx1))
        Dx = -2 * (dx1 + dx2) / (dx3 * (dx3 - dx2) * (dx3 - dx1))
        Ax = -(Bx + Cx + Dx)
        dyp1 = Y[iw, jw + 1] - Y[iw, jw]
        dyp2 = Y[iw, jw + 2] - Y[iw, jw + 1]
        dyp3 = Y[iw, jw + 3] - Y[iw, jw + 2]
        dy1 = dyp1; dy2 = dyp1 + dyp2; dy3 = dyp1 + dyp2 + dyp3
        By = -2 * (dy2 + dy3) / (dy1 * (dy3 - dy1) * (dy2 - dy1))
        Cy = 2 * (dy1 + dy3) / (dy2 * (dy3 - dy2) * (dy2 - dy1))
        Dy = -2 * (dy1 + dy2) / (dy3 * (dy3 - dy2) * (dy3 - dy1))
        Ay = -(By + Cy + Dy)
        wI.append(iw); wJ.append(jw)
        wBx.append(Bx); wCx.append(Cx); wDx.append(Dx); wAx.append(Ax)
        wBy.append(By); wCy.append(Cy); wDy.append(Dy); wAy.append(Ay)
    wallsets = dict(wI=np.array(wI, dtype=np.int64), wJ=np.array(wJ, dtype=np.int64),
                    wBx=np.array(wBx), wCx=np.array(wCx), wDx=np.array(wDx),
                    wAx=np.array(wAx), wBy=np.array(wBy), wCy=np.array(wCy),
                    wDy=np.array(wDy), wAy=np.array(wAy))
    return active1, wallsets


def adi_params(case, mask, m=6, rhomin=None):
    """Geometric rho cycle between sqrt(lam_min(H) lam_min(V)) and
    sqrt(lam_max(H) lam_max(V)).  lam_max ~ max diagonal; lam_min is taken
    as (pi/L)^2 (fundamental mode; the diagonal is a big over-estimate)."""
    dax = -case['bx'][mask.astype(bool)]
    day = -case['by'][mask.astype(bool)]
    a2 = dax.max(); b2 = day.max()
    Lx = case['X'].max() - case['X'].min()
    Ly = case['Y'].max() - case['Y'].min()
    lam_min = (np.pi / Lx) * (np.pi / Ly)
    if rhomin is None:
        rhomin = lam_min
    rmin = rhomin
    rmax = np.sqrt(a2 * b2)
    k = np.arange(m)
    return rmin * (rmax / rmin) ** (k / (m - 1))


# ======================================================================
#  multigrid V-cycle (orchestrated in Python, kernels in numba)
# ======================================================================

def mg_vcycle(levels, u, f0, problem, fine_sets, nu1=2, nu2=2, coarse_sweeps=60):
    """In-place V(nu1,nu2) cycle on u (level-0 array).

    problem: 'psi'      -> unknowns = interior fluid nodes (Dirichlet BCs;
                           the fine outlet extrapolation is applied by the caller)
             'pressure' -> unknowns = per-level active masks (skip-layer rule),
                           homogeneous Neumann BCs on e at every level
    fine_sets: (active1, wallsets) for 'pressure' (active1 must equal
               levels[0]['active']); None for 'psi'
    """
    nlev = len(levels)
    us = [u]
    fs = [f0]

    def smooth_round(l):
        lv = levels[l]
        if problem == 'pressure':
            a = lv['active']
            # BC update FIRST: refreshing the eliminated Neumann boundary
            # values after the sweeps would leave an O(ax*dp0) residual at
            # rows adjacent to the boundary, which pollutes the restricted
            # residual and stalls the cycle (factor ~0.98).  Updating the
            # boundary first leaves the interior rows consistent instead.
            apply_neumann_level(us[l], lv['A_in'], lv['B_in'], lv['C_in'],
                                lv['A_bo'], lv['B_bo'], lv['C_bo'],
                                lv['A_to'], lv['B_to'], lv['C_to'])
            line_sweep_active(us[l], fs[l], a, lv['ax'], lv['bx'], lv['cx'],
                              lv['ay'], lv['by'], lv['cy'], 1.0, 0)
            line_sweep_active(us[l], fs[l], a, lv['ax'], lv['bx'], lv['cx'],
                              lv['ay'], lv['by'], lv['cy'], 1.0, 1)
        else:
            # outlet extrapolation FIRST (homogeneous relation on e), so the
            # rows adjacent to the outlet stay consistent for restriction
            outlet_extrapolate(us[l], lv['jj_out'], lv['A_ou'], lv['B_ou'],
                               lv['C_ou'])
            line_sweep_generic(us[l], fs[l], lv['solid'], lv['ax'], lv['bx'],
                               lv['cx'], lv['ay'], lv['by'], lv['cy'], 1.0, 0)
            line_sweep_generic(us[l], fs[l], lv['solid'], lv['ax'], lv['bx'],
                               lv['cx'], lv['ay'], lv['by'], lv['cy'], 1.0, 1)

    # ---- descent ----
    for l in range(nlev - 1):
        lv = levels[l]
        for _ in range(nu1):
            smooth_round(l)
        r = np.zeros_like(us[l])
        if problem == 'pressure':
            residual_active(r, us[l], fs[l], lv['active'], lv['ax'], lv['bx'],
                            lv['cx'], lv['ay'], lv['by'], lv['cy'])
        else:
            residual_generic(r, us[l], fs[l], lv['solid'], lv['ax'], lv['bx'],
                             lv['cx'], lv['ay'], lv['by'], lv['cy'])
        lvc = levels[l + 1]
        fc = np.zeros((lvc['Nx'], lvc['Ny']))
        mci, mwx0, mwx1, mcj, mwy0, mwy1 = lv['maps']
        restrict_pt_w(r, fc, mci, mwx0, mwx1, mcj, mwy0, mwy1)
        fs.append(fc)
        us.append(np.zeros((lvc['Nx'], lvc['Ny'])))

    # ---- coarsest solve ----
    for _ in range(coarse_sweeps):
        smooth_round(nlev - 1)

    # ---- ascent ----
    for l in range(nlev - 2, -1, -1):
        lv = levels[l]
        if problem == 'pressure':
            valid = lv['active']
        else:
            valid = np.zeros((lv['Nx'], lv['Ny']), dtype=np.uint8)
            sl = lv['solid']
            valid[1:-1, 1:-1] = (sl[1:-1, 1:-1] == 0).astype(np.uint8)
        mci, mwx0, mwx1, mcj, mwy0, mwy1 = lv['maps']
        prolong_add_w(us[l], us[l + 1], valid, mci, mwx0, mwx1, mcj, mwy0, mwy1)
        for _ in range(nu2):
            smooth_round(l)
    return u


# ======================================================================
#  drivers
# ======================================================================

def solve_psi_zeta_adv(case, method='point', omega=1.0, rho_cycle=None,
                       levels=None, maxiter=60000, tol=1e-6,
                       psi=None, zeta=None, quiet=False, theta=1.0):
    """psi-zeta outer loop with selectable psi-equation solver.

    method: 'point' (original GS), 'slor-x', 'slor-y', 'slor-xy', 'adi', 'mg'
    """
    Nx, Ny = case['Nx'], case['Ny']
    if psi is None:
        psi = np.zeros((Nx, Ny)); zeta = np.zeros((Nx, Ny))
        P2.apply_initial_bc(psi, zeta, case['solid'], case['wall'], case['X'], case['Y'],
                            case['jj_out'], case['A_c'], case['B_c'], case['C_c'],
                            case['iW'], case['jW'], case['L'], case['R'], case['U0'], case['H'])
    else:
        psi = psi.copy(); zeta = zeta.copy()
    C = case
    t0 = time.perf_counter()
    hist = []
    it = 0
    err = 1.0
    while err > tol and it < maxiter:
        it += 1
        psi_old = psi.copy()
        zeta_old = zeta.copy()
        f = -zeta

        if method == 'point':
            psi_point_sweep(psi, zeta, C['solid'], C['ax'], C['bx'], C['cx'],
                            C['ay'], C['by'], C['cy'], C['denpsi'], omega)
        elif method == 'slor-x':
            line_sweep_generic(psi, f, C['solid'], C['ax'], C['bx'], C['cx'],
                               C['ay'], C['by'], C['cy'], omega, 0)
        elif method == 'slor-y':
            line_sweep_generic(psi, f, C['solid'], C['ax'], C['bx'], C['cx'],
                               C['ay'], C['by'], C['cy'], omega, 1)
        elif method == 'slor-xy':
            line_sweep_generic(psi, f, C['solid'], C['ax'], C['bx'], C['cx'],
                               C['ay'], C['by'], C['cy'], omega, 0)
            line_sweep_generic(psi, f, C['solid'], C['ax'], C['bx'], C['cx'],
                               C['ay'], C['by'], C['cy'], omega, 1)
        elif method == 'adi':
            rho = rho_cycle[(it - 1) % rho_cycle.size]
            usrc = psi.copy()
            adi_half_generic(psi, usrc, f, C['solid'], C['ax'], C['bx'], C['cx'],
                             C['ay'], C['by'], C['cy'], rho, 0)
            psi_apply_bcs(psi, C['solid'], C['Y'], C['jj_out'], C['A_c'],
                          C['B_c'], C['C_c'], C['U0'], C['H'])
            usrc = psi.copy()
            f = -zeta
            adi_half_generic(psi, usrc, f, C['solid'], C['ax'], C['bx'], C['cx'],
                             C['ay'], C['by'], C['cy'], rho, 1)
            # The Peaceman-Rachford pair leaves high-frequency noise near the
            # cylinder, which the Thom wall formula (1/h^2 ~ 1e7) would
            # amplify into the vorticity field.  Two point sweeps clean the
            # near-wall streamfunction before the zeta update.
            psi_point_sweep(psi, zeta, C['solid'], C['ax'], C['bx'], C['cx'],
                            C['ay'], C['by'], C['cy'], C['denpsi'], 1.0)
            psi_point_sweep(psi, zeta, C['solid'], C['ax'], C['bx'], C['cx'],
                            C['ay'], C['by'], C['cy'], C['denpsi'], 1.0)
        elif method == 'mg':
            mg_vcycle(levels, psi, f, 'psi', None, nu1=2, nu2=2)
        else:
            raise ValueError(method)

        if theta == 1.0:
            psi_apply_bcs(psi, C['solid'], C['Y'], C['jj_out'], C['A_c'],
                          C['B_c'], C['C_c'], C['U0'], C['H'])
        else:
            psi_apply_bcs_damped(psi, theta, C['solid'], C['Y'], C['jj_out'],
                                 C['A_c'], C['B_c'], C['C_c'], C['U0'], C['H'])
        zeta_apply_bcs(zeta, psi, C['solid'], C['wall'], C['X'], C['Y'],
                       C['iW'], C['jW'], C['jj_out'], C['A_c'], C['B_c'], C['C_c'],
                       C['L'], C['R'])
        zeta_sweep(zeta, psi, C['solid'], C['ax'], C['bx'], C['cx'], C['ay'],
                   C['by'], C['cy'], C['dxm'], C['dxp'], C['dym'], C['dyp'],
                   C['Cxm'], C['Cx0'], C['Cxp'], C['Cym'], C['Cy0'], C['Cyp'], 10.0)

        err = max(maxabs_diff(psi, psi_old), maxabs_diff(zeta, zeta_old))
        hist.append(err)
        if err != err:
            print(f"  {method}: DIVERGED (NaN) at iteration {it}")
            break
        if not quiet and it % 5000 == 0:
            print(f"  {method} it={it} err={err:.3e}")
    t = time.perf_counter() - t0
    if not quiet:
        print(f"{method} (omega={omega}): {it} outer iterations, "
              f"err={err:.3e}, {t:.1f}s")
    return dict(method=method, omega=omega, iters=it, err=err, t=t,
                hist=np.array(hist), psi=psi, zeta=zeta)


def solve_pressure_adv(case, S, method='point', omega=1.0, rho_cycle=None,
                       levels=None, active1=None, wallsets=None,
                       maxiter=60000, tol=1e-6, p=None, quiet=False, theta=1.0):
    """Pressure Poisson solve with selectable solver; mirrors the original
    iteration order (solver step -> BCs -> wall -> zero solids -> err)."""
    Nx, Ny = case['Nx'], case['Ny']
    if p is None:
        p = np.zeros((Nx, Ny))
    else:
        p = p.copy()
    C = case
    t0 = time.perf_counter()
    hist = []
    it = 0
    err = 1.0
    while err > tol and it < maxiter:
        it += 1
        p_old = p.copy()

        if method == 'point':
            pressure_point_sweep(p, S, active1, C['ax'], C['bx'], C['cx'],
                                 C['ay'], C['by'], C['cy'], C['denpsi'], omega)
        elif method in ('slor-x', 'slor-y', 'slor-xy'):
            if method in ('slor-x', 'slor-xy'):
                line_sweep_active(p, S, active1, C['ax'], C['bx'], C['cx'],
                                  C['ay'], C['by'], C['cy'], omega, 0)
            if method in ('slor-y', 'slor-xy'):
                line_sweep_active(p, S, active1, C['ax'], C['bx'], C['cx'],
                                  C['ay'], C['by'], C['cy'], omega, 1)
        elif method == 'adi':
            rho = rho_cycle[(it - 1) % rho_cycle.size]
            psrc = p.copy()
            adi_half_active(p, psrc, S, active1, C['ax'], C['bx'], C['cx'],
                            C['ay'], C['by'], C['cy'], rho, 0)
            psrc = p.copy()
            adi_half_active(p, psrc, S, active1, C['ax'], C['bx'], C['cx'],
                            C['ay'], C['by'], C['cy'], rho, 1)
        elif method == 'mg':
            mg_vcycle(levels, p, S, 'pressure', (active1, wallsets), nu1=2, nu2=2)
        else:
            raise ValueError(method)

        if theta == 1.0:
            pressure_apply_bcs(p, C['solid'], C['jj_out'], C['A_inlet'], C['B_inlet'],
                               C['C_inlet'], C['A_bottom'], C['B_bottom'], C['C_bottom'],
                               C['A_top'], C['B_top'], C['C_top'])
        else:
            pressure_apply_bcs_damped(p, theta, C['solid'], C['jj_out'], C['A_inlet'],
                                      C['B_inlet'], C['C_inlet'], C['A_bottom'],
                                      C['B_bottom'], C['C_bottom'], C['A_top'],
                                      C['B_top'], C['C_top'])
        wall_update(p, S, wallsets['wI'], wallsets['wJ'], wallsets['wBx'],
                    wallsets['wCx'], wallsets['wDx'], wallsets['wAx'],
                    wallsets['wBy'], wallsets['wCy'], wallsets['wDy'], wallsets['wAy'])
        zero_non_wall_solid(p, C['solid'], C['wall'])

        err = maxabs_diff(p, p_old)
        hist.append(err)
        if err != err:
            print(f"  pressure {method}: DIVERGED (NaN) at iteration {it}")
            break
        if not quiet and it % 2000 == 0:
            print(f"  pressure {method} it={it} err={err:.3e}")
    t = time.perf_counter() - t0
    if not quiet:
        print(f"pressure {method} (omega={omega}): {it} iterations, "
              f"err={err:.3e}, {t:.1f}s")
    return dict(method=method, omega=omega, iters=it, err=err, t=t,
                hist=np.array(hist), p=p)
