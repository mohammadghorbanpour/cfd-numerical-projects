function res = project2_adv(solver, opts)
%PROJECT2_ADV  Project 2 with advanced linear solvers: SLOR, ADI, multigrid.
%
%   res = project2_adv('SLOR')            % line-SOR (Thomas tridiagonal lines)
%   res = project2_adv('ADI')             % Peaceman-Rachford ADI
%   res = project2_adv('MG')              % multigrid V(2,2), weighted transfers
%   res = project2_adv('GS')              % plain Gauss-Seidel reference
%
%   Same discrete problem as project2.m (identical mesh, stencils, BCs and
%   unknown sets: psi = all fluid nodes, pressure = active set with the
%   skip-layer rule, Thom wall vorticity, one-sided wall stencils).  Only
%   the LINEAR SOLVER changes - every method converges to the same discrete
%   solution as the verified GS reference (see README.md, bench ladder).
%
%   MATLAB mirror of port_adv.py (Python/numba development version).
%   Cross-validated: fields agree to <= 1e-10 relative.
%
%   opts (all optional):
%     .omega     SLOR relaxation, psi AND pressure      (default 1.9)
%     .rho       ADI parameter, psi-zeta outer loop     (default 1e7)
%     .m         pressure ADI cycle length              (default 6)
%     .rhomin    pressure ADI smallest rho              (default 1e4)
%     .nu1/.nu2  MG pre/post smoothing sweeps           (default 2/2)
%     .tol       convergence tolerance, change norm     (default 1e-6)
%     .maxiter   cap, psi-zeta outer iterations         (default 60000)
%     .maxiter_p cap, pressure iterations               (default 60000)
%     .quiet     suppress progress prints               (default false)
%     .save_figs save convergence + field figures       (default false)
%     .outdir    figure folder                          (default results_<solver>)
%
%   Expected iteration counts (Python reference run, tol = 1e-6):
%     psi-zeta outer loop :  GS 28206 | SLOR 11607 (w=1.9) |
%                            ADI 11647 (rho=1e7)  | MG 10883 (V(2,2)/outer)
%     pressure            :  GS 29006 | SOR(1.6) 14604 |
%                            SLOR 4857 (w=1.9) | ADI 5568 (m=6, rhomin=1e4) |
%                            MG 765 cycles V(2,2)
%   The psi-zeta counts all plateau near 11-12k because the explicit
%   vorticity march (not the psi solve) limits the outer loop.
%
%   Runs in MATLAB and GNU Octave (>= 6).  Pure-M loops: Octave (no JIT)
%   is 20-50x slower than the Python/numba version - reduce maxiter for
%   smoke tests there.

% ---------------------------------------------------------------------
if nargin < 1 || isempty(solver), solver = 'SLOR'; end
if nargin < 2 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'omega'),    opts.omega    = 1.9;   end
if ~isfield(opts, 'rho'),      opts.rho      = 1e7;   end
if ~isfield(opts, 'm'),        opts.m        = 6;     end
if ~isfield(opts, 'rhomin'),   opts.rhomin   = 1e4;   end
if ~isfield(opts, 'nu1'),      opts.nu1      = 2;     end
if ~isfield(opts, 'nu2'),      opts.nu2      = 2;     end
if ~isfield(opts, 'tol'),      opts.tol      = 1e-6;  end
if ~isfield(opts, 'maxiter'),  opts.maxiter  = 60000; end
if ~isfield(opts, 'maxiter_p'),opts.maxiter_p= 60000; end
if ~isfield(opts, 'quiet'),    opts.quiet    = false; end
if ~isfield(opts, 'save_figs'),opts.save_figs= false; end
if ~isfield(opts, 'outdir'),   opts.outdir   = sprintf('results_%s', lower(solver)); end

isOctave = exist('OCTAVE_VERSION', 'builtin') == 5;
if isOctave && isempty(getenv('DISPLAY'))
    set(0, 'defaultfigurevisible', 'off'); %#ok<*NOUPD*>
end
tAll = tic;

% ====================================================================
% 1. MESH  (identical to project2.m / the PDF)
% ====================================================================
L  = 0.100;  H = 0.100;  U0 = 1.0;  R = 0.02;
Nx1 = 91;  Nx2 = 31;  Ny1 = 31;  Ny2 = 71;

theta  = linspace(pi, pi/2, Ny1);
x_cyl  = L + R*cos(theta);
y_cyl  = R*sin(theta);
eta1   = linspace(-1, 1, Nx1);
x_zone1= (L-R)*0.5*(1.0 + tanh(2*eta1)/tanh(2));
x_dist = [x_zone1(1:end-1), x_cyl];
Nx     = length(x_dist);
eta_y  = linspace(-1, 1, Ny2);
y_zone2= R + (H-R)*0.5*(1.0 + tanh(2*eta_y)/tanh(2));
y_dist = [y_cyl, y_zone2(2:end)];
Ny     = length(y_dist);
[X, Y] = ndgrid(x_dist, y_dist);

cylinder = false(Nx, Ny);
Wall     = false(Nx, Ny);
start_i  = Nx - Nx2 + 1;
for k = 1:Ny1
    Wall(start_i + k - 1, k) = true;
end
for i = 1:Nx
    for j = 1:Ny
        if ~Wall(i,j) && ((X(i,j) - L)^2 + Y(i,j)^2 < R^2)
            cylinder(i,j) = true;
        end
    end
end
SolidMask = Wall | cylinder;
[iW, jW]  = find(Wall);

validOut = ~SolidMask(end, :);
jj_out   = find(validOut);
jj_out   = jj_out(jj_out > 1 & jj_out < Ny);
h1o = X(end, jj_out)   - X(end-1, jj_out);
h2o = X(end-1, jj_out) - X(end-2, jj_out);
A_coeff = (2.*h1o + h2o) ./ (h1o.*(h1o + h2o));
B_coeff = (h1o + h2o)   ./ (h1o.*h2o);
C_coeff =  h1o          ./ (h2o.*(h1o + h2o));

hx1 = X(2, 1) - X(1, 1);   hx2 = X(3, 1) - X(2, 1);
A_inlet  = (2*hx1 + hx2) / (hx1*(hx1 + hx2));
B_inlet  = (hx1 + hx2)   / (hx1*hx2);
C_inlet  =  hx1          / (hx2*(hx1 + hx2));
hy1 = Y(1, 2) - Y(1, 1);   hy2 = Y(1, 3) - Y(1, 2);
A_bottom = (2*hy1 + hy2) / (hy1*(hy1 + hy2));
B_bottom = (hy1 + hy2)   / (hy1*hy2);
C_bottom =  hy1          / (hy2*(hy1 + hy2));
hyN1 = Y(1, end) - Y(1, end-1);  hyN2 = Y(1, end-1) - Y(1, end-2);
A_top    = (2*hyN1 + hyN2) / (hyN1*(hyN1 + hyN2));
B_top    = (hyN1 + hyN2)   / (hyN1*hyN2);
C_top    =  hyN1           / (hyN2*(hyN1 + hyN2));

% ---- second-derivative + convective stencil coefficients -------------
ax = zeros(Nx, Ny); bx = zeros(Nx, Ny); cx = zeros(Nx, Ny);
ay = zeros(Nx, Ny); by = zeros(Nx, Ny); cy = zeros(Nx, Ny);
dxm = zeros(Nx, Ny); dxp = zeros(Nx, Ny);
dym = zeros(Nx, Ny); dyp = zeros(Nx, Ny);
xden = zeros(Nx, Ny); yden = zeros(Nx, Ny);
Cxm = zeros(Nx, Ny); Cx0 = zeros(Nx, Ny); Cxp = zeros(Nx, Ny);
Cym = zeros(Nx, Ny); Cy0 = zeros(Nx, Ny); Cyp = zeros(Nx, Ny);
denpsi = zeros(Nx, Ny);
for i = 2:Nx-1
    for j = 2:Ny-1
        dxminus = X(i,j) - X(i-1,j);  dxplus = X(i+1,j) - X(i,j);
        dyminus = Y(i,j) - Y(i,j-1);  dyplus = Y(i,j+1) - Y(i,j);
        ax(i,j) =  2.0 / (dxminus * (dxminus + dxplus));
        bx(i,j) = -2.0 / (dxminus * dxplus);
        cx(i,j) =  2.0 / (dxplus  * (dxminus + dxplus));
        ay(i,j) =  2.0 / (dyminus * (dyminus + dyplus));
        by(i,j) = -2.0 / (dyminus * dyplus);
        cy(i,j) =  2.0 / (dyplus  * (dyminus + dyplus));
        dxm(i,j) = dxminus;  dxp(i,j) = dxplus;
        dym(i,j) = dyminus;  dyp(i,j) = dyplus;
        xden(i,j) = dxplus*dxminus*(dxplus + dxminus);
        yden(i,j) = dyplus*dyminus*(dyplus + dyminus);
        Cxm(i,j) = -dxplus^2  / xden(i,j);
        Cx0(i,j) = (dxplus^2 - dxminus^2) / xden(i,j);
        Cxp(i,j) =  dxminus^2 / xden(i,j);
        Cym(i,j) = -dyplus^2  / yden(i,j);
        Cy0(i,j) = (dyplus^2 - dyminus^2) / yden(i,j);
        Cyp(i,j) =  dyminus^2 / yden(i,j);
        denpsi(i,j) = -(bx(i,j) + by(i,j));
    end
end

% ---- initial fields + BCs (warm start) -------------------------------
psi  = zeros(Nx, Ny);  zeta = zeros(Nx, Ny);  p = zeros(Nx, Ny);
psi(1, :)   = U0 * Y(1, :);
psi(:, end) = U0 * H;
psi(:, 1)   = 0.0;
psi(end, jj_out) = (B_coeff.*psi(end-1,jj_out) - ...
                    C_coeff.*psi(end-2,jj_out)) ./ A_coeff;
psi(Wall) = 0.0;  psi(cylinder) = 0.0;

zeta(1,:) = 0;
for i = 2:Nx-1
    if ~SolidMask(i,end)
        dymt = Y(i,end) - Y(i,end-1);
        zeta(i,end) = -2*(psi(i,end-1) - psi(i,end)) / dymt^2;
    end
end
for i = 2:Nx-1
    if ~SolidMask(i,1)
        dypt = Y(i,2) - Y(i,1);
        zeta(i,1) = -2*(psi(i,2) - psi(i,1)) / dypt^2;
    end
end
for k = 1:numel(iW)
    i_w = iW(k); j_w = jW(k);
    if i_w < 2 || j_w >= Ny, continue; end
    ip = i_w - 1;  jp = j_w + 1;
    dn = sqrt((X(ip,jp) - L)^2 + (Y(ip,jp))^2) - R;
    zeta(i_w, j_w) = -2.0 * (psi(ip,jp) - psi(i_w,j_w)) / (dn^2);
end
zeta(end, jj_out) = (B_coeff .* zeta(end-1, jj_out) - ...
                     C_coeff .* zeta(end-2, jj_out)) ./ A_coeff;
zeta(end, 1) = zeta(end, 2);  zeta(end, end) = zeta(end, end-1);
zeta(cylinder) = 0;

% ====================================================================
% 2. PSI-ZETA OUTER LOOP (zeta machinery identical to project2.m,
%    the psi solve is where the solvers differ)
% ====================================================================
Re  = 10;  invRe = 1/Re;
tol = opts.tol;
fluidUnknowns = true(Nx, Ny);
fluidUnknowns(SolidMask) = false;
fluidUnknowns([1 end], :) = false;  fluidUnknowns(:, [1 end]) = false;

psiLevels = buildLevels(X, Y, SolidMask);   % for MG
iteration = 0;  err = 1;
hist = zeros(1, 0);
tPsiZeta = tic;

while err > tol && iteration < opts.maxiter
    iteration = iteration + 1;
    psi_old  = psi;
    zeta_old = zeta;
    fpsi = -zeta;

    switch upper(solver)
        case 'GS'
            psi = psiPointSweep(psi, zeta, SolidMask, ...
                                ax, bx, cx, ay, by, cy, denpsi, 1.0);
        case 'SLOR'
            psi = slorSweep(psi, fpsi, fluidUnknowns, ...
                            ax, bx, cx, ay, by, cy, opts.omega, 0);
            psi = slorSweep(psi, fpsi, fluidUnknowns, ...
                            ax, bx, cx, ay, by, cy, opts.omega, 1);
        case 'ADI'
            usrc = psi;
            psi  = adiHalf(psi, usrc, fpsi, fluidUnknowns, ...
                           ax, bx, cx, ay, by, cy, opts.rho, 0);
            psi  = psiBcs(psi, SolidMask, Y, jj_out, ...
                          A_coeff, B_coeff, C_coeff, U0, H);
            usrc = psi;
            psi  = adiHalf(psi, usrc, fpsi, fluidUnknowns, ...
                           ax, bx, cx, ay, by, cy, opts.rho, 1);
            % The PR pair leaves high-frequency noise near the cylinder;
            % the Thom wall formula (1/h^2 ~ 1e7) would amplify it into
            % zeta.  Two point sweeps clean the near-wall psi first.
            psi = psiPointSweep(psi, zeta, SolidMask, ...
                                ax, bx, cx, ay, by, cy, denpsi, 1.0);
            psi = psiPointSweep(psi, zeta, SolidMask, ...
                                ax, bx, cx, ay, by, cy, denpsi, 1.0);
        case 'MG'
            psi = mgVCycle(psiLevels, psi, fpsi, 'psi', opts.nu1, opts.nu2, 60);
        otherwise
            error('solver %s unknown (GS | SLOR | ADI | MG)', solver);
    end

    % ---- psi boundary conditions ---------------------------------
    psi = psiBcs(psi, SolidMask, Y, jj_out, A_coeff, B_coeff, C_coeff, U0, H);

    % ---- zeta boundary conditions (Thom wall vorticity) -----------
    for i = 2:Nx-1
        if ~SolidMask(i,1)
            zeta(i,1) = -2.0*(psi(i,2) - psi(i,1)) / (Y(i,2)-Y(i,1))^2;
        end
    end
    for i = 2:Nx-1
        if ~SolidMask(i,end)
            zeta(i,end) = -2.0*(psi(i,end-1) - psi(i,end)) / (Y(i,end)-Y(i,end-1))^2;
        end
    end
    for k = 1:numel(iW)
        i_w = iW(k); j_w = jW(k);
        if i_w < 2 || j_w >= Ny, continue; end
        ip = i_w - 1;  jp = j_w + 1;
        if SolidMask(ip,jp), continue; end
        dn = sqrt((X(ip,jp) - L)^2 + (Y(ip,jp))^2) - R;
        zeta(i_w,j_w) = -2.0*(psi(ip,jp) - psi(i_w,j_w)) / (dn^2);
    end
    zeta(end, jj_out) = (B_coeff.*zeta(end-1,jj_out) - ...
                         C_coeff.*zeta(end-2,jj_out)) ./ A_coeff;
    zeta(SolidMask & ~Wall) = 0.0;
    zeta(end, 1) = zeta(end, 2);  zeta(end, end) = zeta(end, end-1);
    zeta(1,:) = 0.0;

    % ---- zeta transport sweep (unchanged explicit march) ----------
    for i = 2:Nx-1
        for j = 2:Ny-1
            if SolidMask(i,j), continue; end
            Dxpsi = (dxm(i,j)^2*psi(i+1,j) + (dxp(i,j)^2 - dxm(i,j)^2)*psi(i,j) ...
                     - dxp(i,j)^2*psi(i-1,j)) / xden(i,j);
            Dypsi = (dym(i,j)^2*psi(i,j+1) + (dyp(i,j)^2 - dym(i,j)^2)*psi(i,j) ...
                     - dyp(i,j)^2*psi(i,j-1)) / yden(i,j);
            diff_n = ax(i,j)*zeta(i-1,j) + cx(i,j)*zeta(i+1,j) + ...
                     ay(i,j)*zeta(i,j-1) + cy(i,j)*zeta(i,j+1);
            conv_n = Dypsi*(Cxm(i,j)*zeta(i-1,j) + Cxp(i,j)*zeta(i+1,j)) ...
                   - Dxpsi*(Cym(i,j)*zeta(i,j-1) + Cyp(i,j)*zeta(i,j+1));
            denom = Dypsi*Cx0(i,j) - Dxpsi*Cy0(i,j) - invRe*(bx(i,j) + by(i,j));
            zeta(i,j) = (invRe*diff_n - conv_n) / denom;
        end
    end

    err = max(max(abs(psi(:) - psi_old(:))), max(abs(zeta(:) - zeta_old(:))));
    hist(iteration) = err; %#ok<AGROW>
    if ~all(isfinite(psi(:))) || ~all(isfinite(zeta(:)))
        error('%s: psi-zeta diverged (NaN) at iteration %d', solver, iteration);
    end
    if ~opts.quiet && mod(iteration, 1000) == 0
        fprintf('psi-zeta %s: iteration %d  err=%.3e\n', upper(solver), iteration, err);
        if isOctave, fflush(stdout); end
    end
end
tPsiZeta = toc(tPsiZeta);
fprintf('%s psi-zeta: %d outer iterations, err=%.2e (%.1fs)\n', ...
        upper(solver), iteration, err, tPsiZeta);
if isOctave, fflush(stdout); end

% velocities from the converged psi
u = zeros(Nx, Ny);  v = zeros(Nx, Ny);
u(2:Nx-1, 2:Ny-1) = Cym(2:Nx-1,2:Ny-1).*psi(2:Nx-1,1:Ny-2) + ...
                    Cy0(2:Nx-1,2:Ny-1).*psi(2:Nx-1,2:Ny-1) + ...
                    Cyp(2:Nx-1,2:Ny-1).*psi(2:Nx-1,3:Ny);
v(2:Nx-1, 2:Ny-1) = -(Cxm(2:Nx-1,2:Ny-1).*psi(1:Nx-2,2:Ny-1) + ...
                     Cx0(2:Nx-1,2:Ny-1).*psi(2:Nx-1,2:Ny-1) + ...
                     Cxp(2:Nx-1,2:Ny-1).*psi(3:Nx,2:Ny-1));

% ====================================================================
% 3. PRESSURE POISSON EQUATION
%    laplacian(p) = Source,   Source = psi_xx psi_yy - psi_xy^2
%    (source assembly identical to project2.m)
% ====================================================================
Source = zeros(Nx, Ny);
for i = 2:Nx-1
    for j = 2:Ny-1
        if SolidMask(i,j) || SolidMask(i+1,j) || SolidMask(i-1,j) || ...
           SolidMask(i,j+1) || SolidMask(i,j-1) || ...
           SolidMask(i+1,j+1) || SolidMask(i+1,j-1) || ...
           SolidMask(i-1,j+1) || SolidMask(i-1,j-1)
            continue;
        end
        Dxx_psi = ax(i,j)*psi(i-1,j) + bx(i,j)*psi(i,j) + cx(i,j)*psi(i+1,j);
        Dyy_psi = ay(i,j)*psi(i,j-1) + by(i,j)*psi(i,j) + cy(i,j)*psi(i,j+1);
        d1 = dxm(i,j);  d2 = dxp(i,j);  e1 = dym(i,j);  e2 = dyp(i,j);
        Xt = d2*d1*(d2+d1);  Yt = e2*e1*(e2+e1);
        C11  =  (d1^2)*(e1^2);       C10  =  (d1^2)*(e2^2 - e1^2);
        C1m1 = -(d1^2)*(e2^2);       C01  =  (d2^2 - d1^2)*(e1^2);
        C00  =  (d2^2 - d1^2)*(e2^2 - e1^2);
        C0m1 = -(d2^2 - d1^2)*(e2^2); Cm11 = -(d2^2)*(e1^2);
        Cm10 = -(d2^2)*(e2^2 - e1^2); Cm1m1=  (d2^2)*(e2^2);
        DyDx = ( C11 *psi(i+1,j+1) + C10 *psi(i+1,j) + C1m1*psi(i+1,j-1) + ...
                 C01 *psi(i,  j+1) + C00 *psi(i,  j) + C0m1*psi(i,  j-1) + ...
                 Cm11*psi(i-1,j+1) + Cm10*psi(i-1,j) + Cm1m1*psi(i-1,j-1) ) ...
               / (Xt*Yt);
        Source(i,j) = Dxx_psi*Dyy_psi - DyDx^2;
    end
end
for k = 1:numel(iW)
    iw = iW(k); jw = jW(k);
    if iw <= 3 || jw >= Ny-2, continue; end
    if SolidMask(iw,jw) || SolidMask(iw,jw+1) || SolidMask(iw,jw+2) || ...
       SolidMask(iw-1,jw) || SolidMask(iw-1,jw+1) || SolidMask(iw-1,jw+2) || ...
       SolidMask(iw-2,jw) || SolidMask(iw-2,jw+1) || SolidMask(iw-2,jw+2)
        continue;
    end
    h1 = X(iw,jw) - X(iw-1,jw);  h2 = X(iw-1,jw) - X(iw-2,jw);
    k1 = Y(iw,jw+1) - Y(iw,jw);  k2 = Y(iw,jw+2) - Y(iw,jw+1);
    psi_xx = (2/(h1*(h1+h2)))*psi(iw,jw) + (-2/(h1*h2))*psi(iw-1,jw) ...
           + (2/(h2*(h1+h2)))*psi(iw-2,jw);
    psi_yy = (2/(k1*(k1+k2)))*psi(iw,jw) + (-2/(k1*k2))*psi(iw,jw+1) ...
           + (2/(k2*(k1+k2)))*psi(iw,jw+2);
    Xd = h1*h2*(h1+h2);  Yd = k1*k2*(k1+k2);
    cx0 = h2*(2*h1+h2);  cxm1 = -(h1+h2)^2;  cxm2 = h1^2;
    cy0 = -k2*(2*k1+k2); cyp1 = (k1+k2)^2;   cyp2 = -k1^2;
    psi_xy = ((cx0*cy0 )*psi(iw,jw)   + (cx0*cyp1)*psi(iw,jw+1) + (cx0*cyp2)*psi(iw,jw+2) + ...
              (cxm1*cy0)*psi(iw-1,jw) + (cxm1*cyp1)*psi(iw-1,jw+1)+ (cxm1*cyp2)*psi(iw-1,jw+2)+ ...
              (cxm2*cy0)*psi(iw-2,jw) + (cxm2*cyp1)*psi(iw-2,jw+1)+ (cxm2*cyp2)*psi(iw-2,jw+2)) ...
             / (Xd*Yd);
    Source(iw,jw) = psi_xx*psi_yy - psi_xy^2;
end

% ---- pressure solve: same solver family -----------------------------
[active1, wsets] = buildPressureSets(X, Y, SolidMask, iW, jW);
pLevels = buildLevels(X, Y, SolidMask);
rhoCycle = adiParams(ax, bx, ay, by, active1, opts.m, opts.rhomin);

iter_p = 0;  err_p = 1;
hist_p = zeros(1, 0);
tP = tic;
while err_p > tol && iter_p < opts.maxiter_p
    iter_p = iter_p + 1;
    p_old = p;

    switch upper(solver)
        case 'GS'
            p = pressurePointSweep(p, Source, active1, ...
                                   ax, bx, cx, ay, by, cy, denpsi, 1.0);
        case 'SLOR'
            p = slorSweep(p, Source, logical(active1), ...
                          ax, bx, cx, ay, by, cy, opts.omega, 0);
            p = slorSweep(p, Source, logical(active1), ...
                          ax, bx, cx, ay, by, cy, opts.omega, 1);
        case 'ADI'
            rho = rhoCycle(mod(iter_p - 1, numel(rhoCycle)) + 1);
            psrc = p;
            p = adiHalf(p, psrc, Source, logical(active1), ...
                        ax, bx, cx, ay, by, cy, rho, 0);
            psrc = p;
            p = adiHalf(p, psrc, Source, logical(active1), ...
                        ax, bx, cx, ay, by, cy, rho, 1);
        case 'MG'
            p = mgVCycle(pLevels, p, Source, 'pressure', opts.nu1, opts.nu2, 60);
        otherwise
            error('solver %s unknown', solver);
    end

    % BCs, wall nodes, solid zeros - the original iteration order
    p(1, :)   = (B_inlet * p(2, :) - C_inlet * p(3, :)) / A_inlet;
    p(:, 1)   = (B_bottom * p(:, 2) - C_bottom * p(:, 3)) / A_bottom;
    p(:, end) = (B_top * p(:, end-1) - C_top * p(:, end-2)) / A_top;
    p(end, jj_out) = 0.0;
    p = wallUpdate(p, Source, wsets);
    p(SolidMask & ~Wall) = 0.0;

    err_p = max(abs(p(:) - p_old(:)));
    hist_p(iter_p) = err_p; %#ok<AGROW>
    if ~all(isfinite(p(:)))
        error('%s: pressure diverged (NaN) at iteration %d', solver, iter_p);
    end
    if ~opts.quiet && mod(iter_p, 1000) == 0
        fprintf('pressure %s: iteration %d  err=%.3e\n', upper(solver), iter_p, err_p);
        if isOctave, fflush(stdout); end
    end
end
tP = toc(tP);
fprintf('%s pressure: %d iterations, err=%.2e (%.1fs)\n', ...
        upper(solver), iter_p, err_p, tP);
if isOctave, fflush(stdout); end

% ====================================================================
% 4. DIAGNOSTICS / OUTPUT
% ====================================================================
res = struct();
res.solver = upper(solver);
res.psi = psi;  res.zeta = zeta;  res.p = p;  res.u = u;  res.v = v;
res.iters = iteration;    res.err = err;
res.iters_p = iter_p;     res.err_p = err_p;
res.hist = hist;  res.hist_p = hist_p;
res.max_psi = max(psi(:));
res.max_abs_zeta = max(abs(zeta(:)));
res.max_u = max(u(:));
res.p_range = [min(p(:)), max(p(:))];
res.t = toc(tAll);

fprintf('max psi = %.6f | max|zeta| = %.2f | max u = %.4f | p in [%.4f, %.4f]\n', ...
        res.max_psi, res.max_abs_zeta, res.max_u, res.p_range(1), res.p_range(2));
if isOctave, fflush(stdout); end

if opts.save_figs
    if ~exist(opts.outdir, 'dir'), mkdir(opts.outdir); end
    fg = figure('position', [100 100 900 700]);
    subplot(2,2,1);
    semilogy(find(hist > 0), hist(hist > 0), 'b-');  grid on;
    xlabel('outer iteration'); ylabel('err');
    title(sprintf('\\psi-\\zeta %s: %d iters', upper(solver), iteration));
    subplot(2,2,2);
    semilogy(find(hist_p > 0), hist_p(hist_p > 0), 'r-'); grid on;
    xlabel('iteration'); ylabel('err');
    title(sprintf('pressure %s: %d iters', upper(solver), iter_p));
    subplot(2,2,3);
    contourf(X, Y, psi, 30, 'linecolor', 'none'); axis equal;
    axis([0 L 0 H]); colormap(jet); colorbar; title('\psi');
    subplot(2,2,4);
    contourf(X, Y, p, 30, 'linecolor', 'none'); axis equal;
    axis([0 L 0 H]); colormap(jet); colorbar; title('p');
    print(fg, fullfile(opts.outdir, 'adv_summary.png'), '-dpng', '-r110');
end
end

% =====================================================================
%  LOCAL FUNCTIONS  (mirror of the port_adv.py kernels, 1-based)
% =====================================================================

function x = thomasSolve(sub, dia, sup, rhs)
% Thomas algorithm (no pivoting), same arithmetic order as the Python.
n = numel(dia);
cpr = zeros(n, 1);  d = zeros(n, 1);  x = zeros(n, 1);
cpr(1) = sup(1) / dia(1);
d(1) = rhs(1) / dia(1);
for k = 2:n
    m = 1.0 / (dia(k) - sub(k) * cpr(k-1));
    if k < n, cpr(k) = sup(k) * m; end
    d(k) = (rhs(k) - sub(k) * d(k-1)) * m;
end
x(n) = d(n);
for k = n-1:-1:1
    x(k) = d(k) - cpr(k) * x(k+1);
end
end

function psi = psiPointSweep(psi, zeta, solid, ax, bx, cx, ay, by, cy, denpsi, omega)
[Nx, Ny] = size(psi);
for i = 2:Nx-1
    for j = 2:Ny-1
        if solid(i,j), continue; end
        rhs = ax(i,j)*psi(i-1,j) + cx(i,j)*psi(i+1,j) + ...
              ay(i,j)*psi(i,j-1) + cy(i,j)*psi(i,j+1) + zeta(i,j);
        psi(i,j) = (1 - omega)*psi(i,j) + omega*(rhs / denpsi(i,j));
    end
end
end

function psi = psiBcs(psi, solid, Y, jj_out, A_c, B_c, C_c, U0, H)
[Nx, Ny] = size(psi);
psi(1, :)   = U0 * Y(1, :);
psi(:, 1)   = 0.0;
psi(:, end) = U0 * H;
psi(end, jj_out) = (B_c .* psi(end-1, jj_out) - ...
                    C_c .* psi(end-2, jj_out)) ./ A_c;
psi(solid) = 0.0;
end

function u = slorSweep(u, f, unknowns, ax, bx, cx, ay, by, cy, omega, direction)
% Line-SOR over segments of consecutive unknowns.  Anchors (nodes just
% outside a segment) keep their values.  Line diagonal = bx + by.
[Nx, Ny] = size(u);
if direction == 0
    for j = 2:Ny-1
        i = 2;
        while i <= Nx-1
            if ~unknowns(i,j), i = i + 1; continue; end
            k0 = i;
            while i <= Nx-1 && unknowns(i,j), i = i + 1; end
            k1 = i - 1;
            n = k1 - k0 + 1;
            sub = zeros(n,1); dia = zeros(n,1); sup = zeros(n,1); rhs = zeros(n,1);
            for k = 1:n
                kk = k0 + k - 1;
                sub(k) = ax(kk,j); dia(k) = bx(kk,j) + by(kk,j); sup(k) = cx(kk,j);
                r = f(kk,j) - (ay(kk,j)*u(kk,j-1) + cy(kk,j)*u(kk,j+1));
                if k == 1,  r = r - ax(kk,j)*u(k0-1,j); end
                if k == n,  r = r - cx(kk,j)*u(k1+1,j); end
                rhs(k) = r;
            end
            x = thomasSolve(sub, dia, sup, rhs);
            for k = 1:n
                kk = k0 + k - 1;
                u(kk,j) = (1 - omega)*u(kk,j) + omega*x(k);
            end
        end
    end
else
    for i = 2:Nx-1
        j = 2;
        while j <= Ny-1
            if ~unknowns(i,j), j = j + 1; continue; end
            k0 = j;
            while j <= Ny-1 && unknowns(i,j), j = j + 1; end
            k1 = j - 1;
            n = k1 - k0 + 1;
            sub = zeros(n,1); dia = zeros(n,1); sup = zeros(n,1); rhs = zeros(n,1);
            for k = 1:n
                kk = k0 + k - 1;
                sub(k) = ay(i,kk); dia(k) = by(i,kk) + bx(i,kk); sup(k) = cy(i,kk);
                r = f(i,kk) - (ax(i,kk)*u(i-1,kk) + cx(i,kk)*u(i+1,kk));
                if k == 1,  r = r - ay(i,kk)*u(i,k0-1); end
                if k == n,  r = r - cy(i,kk)*u(i,k1+1); end
                rhs(k) = r;
            end
            x = thomasSolve(sub, dia, sup, rhs);
            for k = 1:n
                kk = k0 + k - 1;
                u(i,kk) = (1 - omega)*u(i,kk) + omega*x(k);
            end
        end
    end
end
end

function u = adiHalf(u, usrc, f, unknowns, ax, bx, cx, ay, by, cy, rho, direction)
% One Peaceman-Rachford half-step of A u = f (A = H + V, neg-definite):
%   x-half:  (H - rho I) u* = f - (V + rho I) u^n      (tridiagonal in i)
%   y-half:  symmetric.
% The explicit terms read the SNAPSHOT usrc (the pre-half state); the
% implicit terms are solved exactly per segment.
[Nx, Ny] = size(u);
if direction == 0
    for j = 2:Ny-1
        i = 2;
        while i <= Nx-1
            if ~unknowns(i,j), i = i + 1; continue; end
            k0 = i;
            while i <= Nx-1 && unknowns(i,j), i = i + 1; end
            k1 = i - 1;
            n = k1 - k0 + 1;
            sub = zeros(n,1); dia = zeros(n,1); sup = zeros(n,1); rhs = zeros(n,1);
            for k = 1:n
                kk = k0 + k - 1;
                sub(k) = ax(kk,j); dia(k) = bx(kk,j) - rho; sup(k) = cx(kk,j);
                r = f(kk,j) - (ay(kk,j)*usrc(kk,j-1) + by(kk,j)*usrc(kk,j) ...
                     + cy(kk,j)*usrc(kk,j+1)) - rho*usrc(kk,j);
                if k == 1,  r = r - ax(kk,j)*usrc(k0-1,j); end
                if k == n,  r = r - cx(kk,j)*usrc(k1+1,j); end
                rhs(k) = r;
            end
            x = thomasSolve(sub, dia, sup, rhs);
            for k = 1:n, u(k0+k-1, j) = x(k); end
        end
    end
else
    for i = 2:Nx-1
        j = 2;
        while j <= Ny-1
            if ~unknowns(i,j), j = j + 1; continue; end
            k0 = j;
            while j <= Ny-1 && unknowns(i,j), j = j + 1; end
            k1 = j - 1;
            n = k1 - k0 + 1;
            sub = zeros(n,1); dia = zeros(n,1); sup = zeros(n,1); rhs = zeros(n,1);
            for k = 1:n
                kk = k0 + k - 1;
                sub(k) = ay(i,kk); dia(k) = by(i,kk) - rho; sup(k) = cy(i,kk);
                r = f(i,kk) - (ax(i,kk)*usrc(i-1,kk) + bx(i,kk)*usrc(i,kk) ...
                     + cx(i,kk)*usrc(i+1,kk)) - rho*usrc(i,kk);
                if k == 1,  r = r - ay(i,kk)*usrc(i,k0-1); end
                if k == n,  r = r - cy(i,kk)*usrc(i,k1+1); end
                rhs(k) = r;
            end
            x = thomasSolve(sub, dia, sup, rhs);
            for k = 1:n, u(i, k0+k-1) = x(k); end
        end
    end
end
end

function p = pressurePointSweep(p, S, active1, ax, bx, cx, ay, by, cy, denp, omega)
[Nx, Ny] = size(p);
for i = 2:Nx-1
    for j = 2:Ny-1
        if ~active1(i,j), continue; end
        rhs = ax(i,j)*p(i-1,j) + cx(i,j)*p(i+1,j) + ...
              ay(i,j)*p(i,j-1) + cy(i,j)*p(i,j+1) - S(i,j);
        p(i,j) = (1 - omega)*p(i,j) + omega*(rhs / denp(i,j));
    end
end
end

function [active1, wsets] = buildPressureSets(X, Y, solid, iW, jW)
% active set (skip-layer rule) + one-sided wall stencils (original guards)
[Nx, Ny] = size(solid);
active1 = false(Nx, Ny);
for i = 2:Nx-1
    for j = 2:Ny-1
        if solid(i,j) || solid(i+1,j) || solid(i-1,j) || ...
           solid(i,j+1) || solid(i,j-1)
            continue;
        end
        active1(i,j) = true;
    end
end
wI = []; wJ = []; wBx = []; wCx = []; wDx = []; wAx = [];
wBy = []; wCy = []; wDy = []; wAy = [];
for k = 1:numel(iW)
    iw = iW(k); jw = jW(k);
    if iw <= 4 || jw >= Ny-3, continue; end
    if solid(iw-1,jw) || solid(iw-2,jw) || solid(iw-3,jw) || ...
       solid(iw,jw+1) || solid(iw,jw+2) || solid(iw,jw+3)
        continue;
    end
    dxm1 = X(iw,jw) - X(iw-1,jw);  dxm2 = X(iw-1,jw) - X(iw-2,jw);
    dxm3 = X(iw-2,jw) - X(iw-3,jw);
    dx1 = dxm1;  dx2 = dxm1 + dxm2;  dx3 = dxm1 + dxm2 + dxm3;
    Bx = -2*(dx2 + dx3) / (dx1*(dx3 - dx1)*(dx2 - dx1));
    Cx =  2*(dx1 + dx3) / (dx2*(dx3 - dx2)*(dx2 - dx1));
    Dx = -2*(dx1 + dx2) / (dx3*(dx3 - dx2)*(dx3 - dx1));
    Ax = -(Bx + Cx + Dx);
    dyp1 = Y(iw,jw+1) - Y(iw,jw);  dyp2 = Y(iw,jw+2) - Y(iw,jw+1);
    dyp3 = Y(iw,jw+3) - Y(iw,jw+2);
    dy1 = dyp1;  dy2 = dyp1 + dyp2;  dy3 = dyp1 + dyp2 + dyp3;
    By = -2*(dy2 + dy3) / (dy1*(dy3 - dy1)*(dy2 - dy1));
    Cy =  2*(dy1 + dy3) / (dy2*(dy3 - dy2)*(dy2 - dy1));
    Dy = -2*(dy1 + dy2) / (dy3*(dy3 - dy2)*(dy3 - dy1));
    Ay = -(By + Cy + Dy);
    wI(end+1) = iw;  wJ(end+1) = jw; %#ok<AGROW>
    wBx(end+1) = Bx; wCx(end+1) = Cx; wDx(end+1) = Dx; wAx(end+1) = Ax; %#ok<AGROW>
    wBy(end+1) = By; wCy(end+1) = Cy; wDy(end+1) = Dy; wAy(end+1) = Ay; %#ok<AGROW>
end
wsets = struct('wI', wI(:)', 'wJ', wJ(:)', 'wBx', wBx(:)', 'wCx', wCx(:)', ...
               'wDx', wDx(:)', 'wAx', wAx(:)', 'wBy', wBy(:)', 'wCy', wCy(:)', ...
               'wDy', wDy(:)', 'wAy', wAy(:)');
end

function p = wallUpdate(p, S, wsets)
for k = 1:numel(wsets.wI)
    iw = wsets.wI(k);  jw = wsets.wJ(k);
    term_X = -(wsets.wBx(k)*p(iw-1,jw) + wsets.wCx(k)*p(iw-2,jw) + ...
               wsets.wDx(k)*p(iw-3,jw));
    term_Y = -(wsets.wBy(k)*p(iw,jw+1) + wsets.wCy(k)*p(iw,jw+2) + ...
               wsets.wDy(k)*p(iw,jw+3));
    p(iw,jw) = (term_X + term_Y + S(iw,jw)) / (wsets.wAx(k) + wsets.wAy(k));
end
end

function rhoCycle = adiParams(ax, bx, ay, by, mask, m, rhomin)
% geometric rho cycle: rhomin ... sqrt(lam_maxH * lam_maxV)
dax = -bx(mask);  day = -by(mask);
a2 = max(dax(:));  b2 = max(day(:));
rmax = sqrt(a2 * b2);
kk = 0:m-1;
rhoCycle = rhomin * (rmax / rhomin).^(kk / (m - 1));
end

% ---- multigrid -------------------------------------------------------

function levels = buildLevels(X, Y, solid)
% semi-coarsened hierarchy: every 2nd point, OR-restricted solid mask
levels = {};
l = 1;
Xl = X;  Yl = Y;  sl = solid;
while min(size(Xl,1), size(Xl,2)) >= 5
    lv = makeLevel(Xl, Yl, sl);
    levels{l} = lv; %#ok<AGROW>
    Xc = Xl(1:2:end, 1:2:end);  Yc = Yl(1:2:end, 1:2:end);
    sc = orRestrict(sl);
    Xl = Xc;  Yl = Yc;  sl = sc;
    l = l + 1;
end
% last level needs no transfer maps
end

function lv = makeLevel(X, Y, solid)
[Nx, Ny] = size(X);
z = zeros(Nx, Ny);
ax = z; bx = z; cx = z; ay = z; by = z; cy = z;
for i = 2:Nx-1
    for j = 2:Ny-1
        dxm = X(i,j) - X(i-1,j);  dxp = X(i+1,j) - X(i,j);
        dym = Y(i,j) - Y(i,j-1);  dyp = Y(i,j+1) - Y(i,j);
        ax(i,j) =  2.0/(dxm*(dxm+dxp));  bx(i,j) = -2.0/(dxm*dxp);
        cx(i,j) =  2.0/(dxp*(dxm+dxp));
        ay(i,j) =  2.0/(dym*(dym+dyp));  by(i,j) = -2.0/(dym*dyp);
        cy(i,j) =  2.0/(dyp*(dym+dyp));
    end
end
hx1 = X(2,1) - X(1,1);  hx2 = X(3,1) - X(2,1);
A_in = (2*hx1+hx2)/(hx1*(hx1+hx2));  B_in = (hx1+hx2)/(hx1*hx2);
C_in = hx1/(hx2*(hx1+hx2));
hy1 = Y(1,2) - Y(1,1);  hy2 = Y(1,3) - Y(1,2);
A_bo = (2*hy1+hy2)/(hy1*(hy1+hy2));  B_bo = (hy1+hy2)/(hy1*hy2);
C_bo = hy1/(hy2*(hy1+hy2));
hyN1 = Y(1,Ny) - Y(1,Ny-1);  hyN2 = Y(1,Ny-1) - Y(1,Ny-2);
A_to = (2*hyN1+hyN2)/(hyN1*(hyN1+hyN2));  B_to = (hyN1+hyN2)/(hyN1*hyN2);
C_to = hyN1/(hyN2*(hyN1+hyN2));
hx1o = X(Nx,1) - X(Nx-1,1);  hx2o = X(Nx-1,1) - X(Nx-2,1);
A_ou = (2*hx1o+hx2o)/(hx1o*(hx1o+hx2o));  B_ou = (hx1o+hx2o)/(hx1o*hx2o);
C_ou = hx1o/(hx2o*(hx1o+hx2o));
jo = find(~solid(Nx,:));  jo = jo(jo > 1 & jo < Ny);
lv = struct('X', X, 'Y', Y, 'solid', solid, ...
            'ax', ax, 'bx', bx, 'cx', cx, 'ay', ay, 'by', by, 'cy', cy, ...
            'A_in', A_in, 'B_in', B_in, 'C_in', C_in, ...
            'A_bo', A_bo, 'B_bo', B_bo, 'C_bo', C_bo, ...
            'A_to', A_to, 'B_to', B_to, 'C_to', C_to, ...
            'A_ou', A_ou, 'B_ou', B_ou, 'C_ou', C_ou, 'jj_out', jo, ...
            'Nx', Nx, 'Ny', Ny);
end

function out = orRestrict(solid)
[Nx, Ny] = size(solid);
nx = ceil(Nx/2);  ny = ceil(Ny/2);
out = false(nx, ny);
for ci = 1:nx
    i2 = min(2*ci, Nx);
    for cj = 1:ny
        j2 = min(2*cj, Ny);
        out(ci,cj) = solid(2*ci-1, 2*cj-1) | solid(i2, 2*cj-1) | ...
                     solid(2*ci-1, j2) | solid(i2, j2);
    end
end
end

function lv = attachMaps(lv, Xc, Yc)
[mci, mwx0, mwx1] = buildMaps(lv.X(:,1), Xc(:,1));
[mcj, mwy0, mwy1] = buildMaps(lv.Y(1,:)', Yc(1,:)');
lv.mci = mci; lv.mwx0 = mwx0; lv.mwx1 = mwx1;
lv.mcj = mcj; lv.mwy0 = mwy0; lv.mwy1 = mwy1;
end

function [mci, mwx0, mwx1] = buildMaps(xf, xc)
% distance-weighted prolongation map fine -> coarse (1-based).
Nxf = numel(xf);  Nxc = numel(xc);
mci = zeros(Nxf,1); mwx0 = zeros(Nxf,1); mwx1 = zeros(Nxf,1);
for fi = 1:Nxf
    f0 = fi - 1;                       % 0-based fine index
    if mod(f0, 2) == 0                 % fine node coincides with coarse
        mci(fi) = f0/2 + 1;  mwx0(fi) = 1.0;  mwx1(fi) = 0.0;
    elseif (f0-1)/2 + 2 > Nxc          % boundary odd node: clamp
        mci(fi) = Nxc;  mwx0(fi) = 1.0;  mwx1(fi) = 0.0;
    else
        c0 = (f0-1)/2;                 % 0-based coarse below
        mci(fi) = c0 + 1;
        mwx0(fi) = (xc(c0+2) - xf(fi)) / (xc(c0+2) - xc(c0+1));
        mwx1(fi) = 1.0 - mwx0(fi);
    end
end
end

function rc = restrictWImpl(rf, lv, lvc)
rc = zeros(lvc.Nx, lvc.Ny);
mci = lv.mci; mwx0 = lv.mwx0; mwx1 = lv.mwx1;
mcj = lv.mcj; mwy0 = lv.mwy0; mwy1 = lv.mwy1;
for ci = 2:lvc.Nx-1
    for cj = 2:lvc.Ny-1
        s = 0.0;
        for di = -1:1
            fi = 2*(ci-1) + 1 + di;    % 1-based fine index of coarse ci
            if fi < 2, continue; end
            mfi = mci(fi);
            if mfi == ci
                if di == -1, wx = mwx1(fi); elseif di == 0, wx = 1.0; else, wx = mwx0(fi); end
            elseif mfi + 1 == ci
                wx = mwx1(fi);
            else
                continue;
            end
            if wx == 0, continue; end
            for dj = -1:1
                fj = 2*(cj-1) + 1 + dj;
                if fj < 2, continue; end
                mfj = mcj(fj);
                if mfj == cj
                    if dj == -1, wy = mwy1(fj); elseif dj == 0, wy = 1.0; else, wy = mwy0(fj); end
                elseif mfj + 1 == cj
                    wy = mwy1(fj);
                else
                    continue;
                end
                if wy == 0, continue; end
                s = s + wx * wy * rf(fi, fj);
            end
        end
        rc(ci, cj) = 0.25 * s;
    end
end
end

function uf = prolongAddW(uf, ec, valid, lv)
Nxf = size(uf,1);  Nyf = size(uf,2);
mci = lv.mci; mwx0 = lv.mwx0; mwx1 = lv.mwx1;
mcj = lv.mcj; mwy0 = lv.mwy0; mwy1 = lv.mwy1;
for i = 2:Nxf-1
    ci = mci(i);  wx0 = mwx0(i);  wx1 = mwx1(i);
    ci1 = ci + 1;
    if wx1 == 0, ci1 = ci; end        % guard: never read ec(end+1, .)
    for j = 2:Nyf-1
        if ~valid(i,j), continue; end
        cj = mcj(j);  wy0 = mwy0(j);  wy1 = mwy1(j);
        cj1 = cj + 1;
        if wy1 == 0, cj1 = cj; end
        uf(i,j) = uf(i,j) + wx0*wy0*ec(ci,cj) + wx0*wy1*ec(ci,cj1) + ...
                              wx1*wy0*ec(ci1,cj) + wx1*wy1*ec(ci1,cj1);
    end
end
end

function u = applyNeumannLevel(u, lv)
u(1,:) = (lv.B_in*u(2,:) - lv.C_in*u(3,:)) / lv.A_in;
u(:,1) = (lv.B_bo*u(:,2) - lv.C_bo*u(:,3)) / lv.A_bo;
u(:,end) = (lv.B_to*u(:,end-1) - lv.C_to*u(:,end-2)) / lv.A_to;
end

function u = outletExtrapolate(u, lv)
jo = lv.jj_out;
u(end, jo) = (lv.B_ou*u(end-1, jo) - lv.C_ou*u(end-2, jo)) / lv.A_ou;
end

function r = residualLevel(r, u, f, mask, lv)
% r = f - A u at masked interior nodes
[Nx, Ny] = size(u);
for i = 2:Nx-1
    for j = 2:Ny-1
        if ~mask(i,j), r(i,j) = 0.0; continue; end
        r(i,j) = f(i,j) - (lv.ax(i,j)*u(i-1,j) + lv.bx(i,j)*u(i,j) + ...
                           lv.cx(i,j)*u(i+1,j) + lv.ay(i,j)*u(i,j-1) + ...
                           lv.by(i,j)*u(i,j) + lv.cy(i,j)*u(i,j+1));
    end
end
end

function u = mgVCycle(levels, u, f0, mode, nu1, nu2, coarseSweeps)
% V(nu1,nu2) cycle.  mode 'psi': unknowns = interior fluid, homogeneous
% outlet extrapolation on e.  mode 'pressure': per-level active masks,
% homogeneous Neumann on e (BC update BEFORE the sweeps: refreshing the
% eliminated boundary values after the sweeps would leave an O(a*dBC)
% residual at boundary-adjacent rows and stall the cycle).
nlev = numel(levels);
if ~isfield(levels{1}, 'mcj')
    for l = 1:nlev-1
        levels{l} = attachMaps(levels{l}, levels{l+1}.X, levels{l+1}.Y);
    end
end
us = cell(1, nlev);  fs = cell(1, nlev);
us{1} = u;  fs{1} = f0;

for l = 1:nlev
    lv = levels{l};
    if strcmp(mode, 'pressure')
        lv.unknowns = activeMask(lv.solid);
    else
        lv.unknowns = interiorFluid(lv.solid);
    end
    levels{l} = lv;
end

for l = 1:nlev-1
    for rep = 1:nu1
        [us{l}, levels{l}] = smoothRound(us{l}, fs{l}, levels{l}, mode);
    end
    r = zeros(size(us{l}));
    r = residualLevel(r, us{l}, fs{l}, levels{l}.unknowns, levels{l});
    fs{l+1} = restrictWImpl(r, levels{l}, levels{l+1});
    us{l+1} = zeros(size(fs{l+1}));
end
for rep = 1:coarseSweeps
    [us{nlev}, levels{nlev}] = smoothRound(us{nlev}, fs{nlev}, levels{nlev}, mode);
end
for l = nlev-1:-1:1
    us{l} = prolongAddW(us{l}, us{l+1}, levels{l}.unknowns, levels{l});
    for rep = 1:nu2
        [us{l}, levels{l}] = smoothRound(us{l}, fs{l}, levels{l}, mode);
    end
end
u = us{1};
end

function [u, lv] = smoothRound(u, f, lv, mode)
if strcmp(mode, 'pressure')
    u = applyNeumannLevel(u, lv);       % BC update FIRST
    u = slorSweep(u, f, lv.unknowns, lv.ax, lv.bx, lv.cx, ...
                  lv.ay, lv.by, lv.cy, 1.0, 0);
    u = slorSweep(u, f, lv.unknowns, lv.ax, lv.bx, lv.cx, ...
                  lv.ay, lv.by, lv.cy, 1.0, 1);
else
    u = outletExtrapolate(u, lv);       % homogeneous outlet on e FIRST
    u = slorSweep(u, f, lv.unknowns, lv.ax, lv.bx, lv.cx, ...
                  lv.ay, lv.by, lv.cy, 1.0, 0);
    u = slorSweep(u, f, lv.unknowns, lv.ax, lv.bx, lv.cx, ...
                  lv.ay, lv.by, lv.cy, 1.0, 1);
end
end

function a = activeMask(solid)
% pressure-like unknown set: interior fluid nodes with no solid 4-neighbour
[Nx, Ny] = size(solid);
a = false(Nx, Ny);
for i = 2:Nx-1
    for j = 2:Ny-1
        if solid(i,j) || solid(i+1,j) || solid(i-1,j) || ...
           solid(i,j+1) || solid(i,j-1)
            continue;
        end
        a(i,j) = true;
    end
end
end

function a = interiorFluid(solid)
a = ~solid;
a([1 end], :) = false;
a(:, [1 end]) = false;
end
