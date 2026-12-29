function res = project2(solver, omega, omegaP, outdir, opts)
%PROJECT2  Steady 2-D channel flow past a cylinder - streamfunction/vorticity.
%
%   res = project2('SOR')      % SOR, omega = 1.2 (psi-zeta), omegaP = 1.6 (pressure)
%   res = project2('GS')       % plain Gauss-Seidel everywhere (omega = 1)
%   res = project2('SOR', 1.8, 1.9, 'mydir', struct('save_figs', true))
%
%   Reconstructed (faithfully, same arithmetic / operation order) from the
%   Project 2 report PDF:
%     "Computational Fluid Dynamics - Project 2
%      steady state flow in a 2-D channel containing a cylinder"
%   Section headers below refer to the pages of that PDF.
%
%   The original report contains two nearly identical code listings
%   (Gauss-Seidel and SOR).  They differ ONLY in the relaxation:
%       x_new = (1-omega)*x_old + omega*x_GS
%   so one parameterized implementation reproduces both exactly
%   (omega = 1  ->  Gauss-Seidel, bit-for-bit the original GS listing).
%
%   Runs in MATLAB and GNU Octave (>= 6).  Octave-only compatibility
%   shims (turbo colormap, clim, prctile, headless figures) are guarded
%   and documented in the README.
%
%   Inputs (all optional):
%     solver  'GS' | 'SOR'                     (default 'SOR')
%     omega   relaxation factor, psi-zeta      (default 1.2 for SOR, 1 for GS)
%     omegaP  relaxation factor, pressure      (default 1.6 for SOR, 1 for GS)
%     outdir  output folder for figures        (default results_<solver>)
%     opts    struct:
%       .save_figs   (false)  save the report figures as PNGs
%       .maxiter     (Inf)    cap on psi-zeta outer iterations
%       .maxiter_p   (Inf)    cap on pressure iterations
%       .record      (true)   record full residual history
%       .quiet       (false)  suppress per-1000-iteration prints
%
%   Output struct res: fields psi, zeta, p, u, v, plus statistics.

% --------------------------------------------------------------------
if nargin < 1 || isempty(solver), solver = 'SOR'; end
if nargin < 2 || isempty(omega)
    if strcmpi(solver, 'GS'), omega = 1.0; else, omega = 1.2; end
end
if nargin < 3 || isempty(omegaP)
    if strcmpi(solver, 'GS'), omegaP = 1.0; else, omegaP = 1.6; end
end
if nargin < 4 || isempty(outdir), outdir = sprintf('results_%s', lower(solver)); end
if nargin < 5 || isempty(opts), opts = struct(); end
if ~isfield(opts, 'save_figs'), opts.save_figs = false; end
if ~isfield(opts, 'maxiter'),   opts.maxiter   = inf;     end
if ~isfield(opts, 'maxiter_p'), opts.maxiter_p = inf;     end
if ~isfield(opts, 'record'),    opts.record    = true;    end
if ~isfield(opts, 'quiet'),     opts.quiet     = false;   end

isOctave = exist('OCTAVE_VERSION', 'builtin') == 5;
if isOctave && isempty(getenv('DISPLAY'))
    set(0, 'defaultfigurevisible', 'off'); %#ok<*NOUPD*>
end

tAll = tic;

% ====================================================================
% 1. MESH  (PDF pp. 1-2)
% ====================================================================
L  = 0.100;      % channel length  [m]
H  = 0.100;      % channel height  [m]
U0 = 1.0;        % inlet velocity  [m/s]
R  = 0.02;       % cylinder radius [m]
Nx1 = 91;  Nx2 = 31;  Ny1 = 31;  Ny2 = 71;

theta = linspace(pi, pi/2, Ny1);
x_cyl = L + R*cos(theta);          % cylinder arc x: L-R ... L
y_cyl = R*sin(theta);              % cylinder arc y:  0  ... R

eta1    = linspace(-1, 1, Nx1);
x_zone1 = (L-R)*0.5*(1.0 + tanh(2*eta1)/tanh(2));   % clustered toward cylinder
x_dist  = [x_zone1(1:end-1), x_cyl];
Nx      = length(x_dist);

eta_y    = linspace(-1, 1, Ny2);
y_zone2  = R + (H-R)*0.5*(1.0 + tanh(2*eta_y)/tanh(2)); % clustered toward cylinder
y_dist   = [y_cyl, y_zone2(2:end)];
Ny       = length(y_dist);

[X, Y] = ndgrid(x_dist, y_dist);

% ---- solid masks (PDF pp. 1-2) --------------------------------------
cylinder = false(Nx, Ny);
Wall     = false(Nx, Ny);
start_i  = Nx - Nx2 + 1;
for k = 1:Ny1
    i = start_i + k - 1;
    j = k;
    Wall(i, j) = true;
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

% ---- outlet nodes for extrapolation BCs (PDF p. 6) -------------------
validOut = ~SolidMask(end, :);
jj_out   = find(validOut);
jj_out   = jj_out(jj_out > 1 & jj_out < Ny);
h1o = X(end, jj_out)   - X(end-1, jj_out);
h2o = X(end-1, jj_out) - X(end-2, jj_out);
A_coeff = (2.*h1o + h2o) ./ (h1o.*(h1o + h2o));
B_coeff = (h1o + h2o)   ./ (h1o.*h2o);
C_coeff =  h1o          ./ (h2o.*(h1o + h2o));

% ---- pressure BC coefficients (PDF pp. 6-7) --------------------------
hx1 = X(2, 1) - X(1, 1);   hx2 = X(3, 1) - X(2, 1);
A_inlet   = (2*hx1 + hx2) / (hx1*(hx1 + hx2));
B_inlet   = (hx1 + hx2)   / (hx1*hx2);
C_inlet   =  hx1          / (hx2*(hx1 + hx2));
hy1  = Y(1, 2) - Y(1, 1);  hy2  = Y(1, 3) - Y(1, 2);
A_bottom  = (2*hy1 + hy2) / (hy1*(hy1 + hy2));
B_bottom  = (hy1 + hy2)   / (hy1*hy2);
C_bottom  =  hy1          / (hy2*(hy1 + hy2));
hyN1 = Y(1, end) - Y(1, end-1);  hyN2 = Y(1, end-1) - Y(1, end-2);
A_top     = (2*hyN1 + hyN2) / (hyN1*(hyN1 + hyN2));
B_top     = (hyN1 + hyN2)   / (hyN1*hyN2);
C_top     =  hyN1           / (hyN2*(hyN1 + hyN2));

% ====================================================================
% 2. SECOND-DERIVATIVE COEFFICIENTS ON THE NON-UNIFORM GRID (PDF p. 6)
%    Dxx(f) = ax f(i-1,j) + bx f(i,j) + cx f(i+1,j)
%    Dyy(f) = ay f(i,j-1) + by f(i,j) + cy f(i,j+1)
% ====================================================================
ax = zeros(Nx, Ny); bx = zeros(Nx, Ny); cx = zeros(Nx, Ny);
ay = zeros(Nx, Ny); by = zeros(Nx, Ny); cy = zeros(Nx, Ny);
% Precomputed first-derivative / mixed stencils used in the zeta equation
% (PDF pp. 9-10).  Identical expressions, factored once for speed:
dxm = zeros(Nx, Ny); dxp = zeros(Nx, Ny);
dym = zeros(Nx, Ny); dyp = zeros(Nx, Ny);
xden = zeros(Nx, Ny); yden = zeros(Nx, Ny);
Cxm = zeros(Nx, Ny); Cx0 = zeros(Nx, Ny); Cxp = zeros(Nx, Ny);
Cym = zeros(Nx, Ny); Cy0 = zeros(Nx, Ny); Cyp = zeros(Nx, Ny);
denpsi = zeros(Nx, Ny);   % -(bx+by), psi Poisson denominator
for i = 2:Nx-1
    for j = 2:Ny-1
        dxminus = X(i,j)   - X(i-1,j);
        dxplus  = X(i+1,j) - X(i,j);
        dyminus = Y(i,j)   - Y(i,j-1);
        dyplus  = Y(i,j+1) - Y(i,j);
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

% ====================================================================
% 3. INITIAL FIELDS + BOUNDARY CONDITIONS (PDF pp. 3, 6-7)
% ====================================================================
psi  = zeros(Nx, Ny);
zeta = zeros(Nx, Ny);
p    = zeros(Nx, Ny);
u    = zeros(Nx, Ny);
v    = zeros(Nx, Ny);

if isfield(opts, 'psi_zeta') && ~isempty(opts.psi_zeta)
    % warm start from given fields (e.g. to run only the pressure solve)
    psi  = opts.psi_zeta{1};
    zeta = opts.psi_zeta{2};
else

% --- psi BCs ---
psi(1, :)   = U0 * Y(1, :);     % inlet: uniform stream psi = U0*y
psi(:, end) = U0 * H;           % top: full flux (slip wall)
psi(:, 1)   = 0.0;              % bottom wall
psi(end, jj_out) = (B_coeff .* psi(end-1, jj_out) - ...
                    C_coeff .* psi(end-2, jj_out)) ./ A_coeff;   % outlet extrapolation
psi(Wall)       = 0.0;
psi(cylinder)   = 0.0;

% --- zeta BCs (Thom wall vorticity; outlet extrapolation) ---
zeta(1,:) = 0;
for i = 2:Nx-1
    if SolidMask(i,end), continue; end
    dymt = Y(i,end) - Y(i,end-1);
    zeta(i,end) = -2*(psi(i,end-1) - psi(i,end)) / dymt^2;
end
for i = 2:Nx-1
    if Wall(i,1) || cylinder(i,1), continue; end
    dypt = Y(i,2) - Y(i,1);
    zeta(i,1) = -2*(psi(i,2) - psi(i,1)) / dypt^2;
end
for k = 1:numel(iW)
    i_w = iW(k); j_w = jW(k);
    if i_w < 2 || j_w >= Ny, continue; end
    ip = i_w - 1;  jp = j_w + 1;
    dn = sqrt((X(ip,jp) - L)^2 + (Y(ip,jp))^2) - R;   % ~normal distance to cylinder
    zeta(i_w, j_w) = -2.0 * (psi(ip,jp) - psi(i_w,j_w)) / (dn^2);
end
zeta(end, jj_out) = (B_coeff .* zeta(end-1, jj_out) - ...
                     C_coeff .* zeta(end-2, jj_out)) ./ A_coeff;
zeta(end, 1)   = zeta(end, 2);
zeta(end, end) = zeta(end, end-1);
zeta(cylinder) = 0;

end % warm start

% --- p BCs (zero field -> no-op here, applied inside the loop too) ---
p(end, jj_out) = 0.0;
p(1, :)    = (B_inlet   * p(2, :)    - C_inlet   * p(3, :))    / A_inlet;
p(:, 1)    = (B_bottom  * p(:, 2)    - C_bottom  * p(:, 3))    / A_bottom;
p(:, end)  = (B_top     * p(:, end-1) - C_top    * p(:, end-2)) / A_top;
p(SolidMask) = 0;

% ====================================================================
% 4. SOLVE PSI-ZETA COUPLED SYSTEM (PDF pp. 8-10 GS, pp. 16-19 SOR)
%    omega = 1  -> Gauss-Seidel (original GS listing)
%    omega > 1  -> SOR          (original SOR listing)
% ====================================================================
Re  = 10;
tol = 1e-6;
invRe = 1/Re;
iteration = 0;
t_psi  = 0;
t_zeta = 0;
err    = 1;
hist   = [];  hist(50000) = 0;  hist = []; %#ok<NASGU>  (grown below)
hist   = zeros(1, 0);
zetaWallRelax = true;   % SOR listing relaxes the wall vorticity too

while err > tol && iteration < opts.maxiter
    iteration = iteration + 1;
    psi_old  = psi;
    zeta_old = zeta;

    % ---- 4a. psi Poisson sweep:  laplacian(psi) = -zeta ------------
    t1 = tic;
    for i = 2:Nx-1
        for j = 2:Ny-1
            if SolidMask(i,j), continue; end
            rhs = ax(i,j)*psi(i-1,j) + cx(i,j)*psi(i+1,j) + ...
                  ay(i,j)*psi(i,j-1) + cy(i,j)*psi(i,j+1) + zeta(i,j);
            psi(i,j) = (1 - omega)*psi(i,j) + omega*(rhs / denpsi(i,j));
        end
    end
    t_psi = t_psi + toc(t1);

    % ---- 4b. psi boundary conditions -------------------------------
    psi(1,:)   = U0*Y(1, :);
    psi(:,1)   = 0.0;
    psi(:,end) = U0*H;
    psi(end, jj_out) = (B_coeff.*psi(end-1,jj_out) - ...
                        C_coeff.*psi(end-2,jj_out)) ./ A_coeff;
    psi(SolidMask) = 0.0;

    % ---- 4c. zeta boundary conditions (Thom formula) ----------------
    t2 = tic;
    for i = 2:Nx-1
        if SolidMask(i,1), continue; end
        dyplus_bottom = Y(i, 2) - Y(i, 1);
        zeta(i, 1) = -2.0 * (psi(i, 2) - psi(i, 1)) / (dyplus_bottom^2);
    end
    for i = 2:Nx-1
        if SolidMask(i,end), continue; end
        dyminus_top = Y(i, end) - Y(i, end-1);
        zeta(i,end) = -2.0*(psi(i,end-1) - psi(i,end)) / (dyminus_top^2);
    end
    for k = 1:numel(iW)
        i_w = iW(k); j_w = jW(k);
        if i_w < 2 || j_w >= Ny, continue; end
        ip = i_w - 1;
        jp = j_w + 1;
        if SolidMask(ip,jp), continue; end
        dn = sqrt((X(ip,jp) - L)^2 + (Y(ip,jp))^2) - R;
        zeta_w_new = -2.0 * (psi(ip,jp) - psi(i_w,j_w)) / (dn^2);
        if zetaWallRelax
            zeta(i_w,j_w) = (1 - omega)*zeta(i_w,j_w) + omega*zeta_w_new;
        else
            zeta(i_w,j_w) = zeta_w_new;
        end
    end
    zeta(end, jj_out) = (B_coeff.*zeta(end-1,jj_out) - ...
                         C_coeff.*zeta(end-2,jj_out)) ./ A_coeff;
    zeta(SolidMask & ~Wall) = 0.0;
    zeta(end, 1)   = zeta(end, 2);
    zeta(end, end) = zeta(end, end-1);
    zeta(1,:)      = 0.0;

    % ---- 4d. zeta transport sweep -----------------------------------
    %   u zeta_x + v zeta_y = (1/Re) laplacian(zeta)
    %   u =  psi_y ,  v = -psi_x     (central differences, non-uniform)
    for i = 2:Nx-1
        for j = 2:Ny-1
            if SolidMask(i,j), continue; end
            dxminus = dxm(i,j); dxplus = dxp(i,j);
            dyminus = dym(i,j); dyplus = dyp(i,j);
            Dxpsi = (dxminus^2*psi(i+1,j) + (dxplus^2 - dxminus^2)*psi(i,j) - dxplus^2*psi(i-1,j) ) ...
                    / (dxplus*dxminus*(dxplus+dxminus));
            Dypsi = (dyminus^2*psi(i,j+1) + (dyplus^2 - dyminus^2)*psi(i,j) - dyplus^2*psi(i,j-1) ) ...
                    / (dyplus*dyminus*(dyplus+dyminus));
            diff_x_neighbors = ax(i,j)*zeta(i-1,j) + cx(i,j)*zeta(i+1,j);
            diff_y_neighbors = ay(i,j)*zeta(i,j-1) + cy(i,j)*zeta(i,j+1);
            conv_x_neighbors = Dypsi * (Cxm(i,j)*zeta(i-1,j) + Cxp(i,j)*zeta(i+1,j));
            conv_y_neighbors = (-Dxpsi) * (Cym(i,j)*zeta(i,j-1) + Cyp(i,j)*zeta(i,j+1));
            rhs_zeta = invRe*(diff_x_neighbors + diff_y_neighbors) - (conv_x_neighbors + conv_y_neighbors);
            denom_zeta = Dypsi*Cx0(i,j) + (-Dxpsi)*Cy0(i,j) - invRe*(bx(i,j) + by(i,j));
            zeta(i,j) = (1 - omega)*zeta(i,j) + omega*(rhs_zeta / denom_zeta);
        end
    end
    t_zeta = t_zeta + toc(t2);

    % ---- 4e. convergence --------------------------------------------
    err = max([ max(abs(psi(:)  - psi_old(:))), ...
                max(abs(zeta(:) - zeta_old(:)))]);
    if opts.record
        hist(end+1) = err; %#ok<AGROW>
    end
    if any(~isfinite(psi(:))) || any(~isfinite(zeta(:)))
        error('Solution diverged (NaN/Inf) at iteration %d.', iteration);
    end
    if ~opts.quiet && mod(iteration, 1000) == 0
        fprintf('iteration=%d  err=%.3e\n', iteration, err);
        if isOctave, fflush(stdout); end
    end
end
if err <= tol
    fprintf('%s (omega=%g): zeta & psi system resolved in %d iterations.\n', ...
            upper(solver), omega, iteration);
else
    fprintf('%s (omega=%g): iteration cap %d reached, err=%.3e.\n', ...
            upper(solver), omega, opts.maxiter, err);
end
if isOctave, fflush(stdout); end

% ====================================================================
% 5. PRESSURE POISSON EQUATION (PDF pp. 10-14 GS, pp. 20-23 SOR)
%    laplacian(p) = Source,   Source = psi_xx psi_yy - psi_xy^2
% ====================================================================
tol_p = 1e-6;
err_p = 1;
iter_p = 0;
Source = zeros(Nx, Ny);

% ---- 5a. source term from converged psi (interior cells) -----------
for i = 2:Nx-1
    for j = 2:Ny-1
        if SolidMask(i,j) || SolidMask(i+1,j) || SolidMask(i-1,j) || ...
           SolidMask(i,j+1) || SolidMask(i,j-1) || ...
           SolidMask(i+1,j+1) || SolidMask(i+1,j-1) || SolidMask(i-1,j+1) || SolidMask(i-1,j-1)
            continue;
        end
        dxminus = dxm(i,j);  dxplus = dxp(i,j);
        dyminus = dym(i,j);  dyplus = dyp(i,j);
        Dxx_psi = ax(i,j)*psi(i-1,j) + bx(i,j)*psi(i,j) + cx(i,j)*psi(i+1,j);
        Dyy_psi = ay(i,j)*psi(i,j-1) + by(i,j)*psi(i,j) + cy(i,j)*psi(i,j+1);
        Xtotal = dxplus*dxminus*(dxplus+dxminus);
        Ytotal = dyplus*dyminus*(dyplus+dyminus);
        C1_1  =  (dxminus^2)*(dyminus^2);
        C1_0  =  (dxminus^2)*(dyplus^2 - dyminus^2);
        C1_m1 = -(dxminus^2)*(dyplus^2);
        C0_1  =  (dxplus^2 - dxminus^2)*(dyminus^2);
        C0_0  =  (dxplus^2 - dxminus^2)*(dyplus^2 - dyminus^2);
        C0_m1 = -(dxplus^2 - dxminus^2)*(dyplus^2);
        Cm1_1 = -(dxplus^2)*(dyminus^2);
        Cm1_0 = -(dxplus^2)*(dyplus^2 - dyminus^2);
        Cm1_m1=  (dxplus^2)*(dyplus^2);
        DyDx_psi = (C1_1  * psi(i+1,j+1) + C1_0  * psi(i+1,j) + C1_m1 * psi(i+1,j-1) + ...
                    C0_1  * psi(i,  j+1) + C0_0  * psi(i,  j) + C0_m1 * psi(i,  j-1) + ...
                    Cm1_1 * psi(i-1,j+1) + Cm1_0 * psi(i-1,j) + Cm1_m1* psi(i-1,j-1) ) / (Xtotal*Ytotal);
        Source(i,j) = (Dxx_psi*Dyy_psi) - (DyDx_psi)^2;
    end
end

% ---- 5b. source term on the cylinder wall nodes ---------------------
for k = 1:numel(iW)
    iw = iW(k); jw = jW(k);
    if iw <= 2 || jw >= Ny-2, continue; end
    if SolidMask(iw,  jw)   || SolidMask(iw,  jw+1) || SolidMask(iw,  jw+2) || ...
       SolidMask(iw-1,jw)   || SolidMask(iw-1,jw+1) || SolidMask(iw-1,jw+2) || ...
       SolidMask(iw-2,jw)   || SolidMask(iw-2,jw+1) || SolidMask(iw-2,jw+2)
        continue;
    end
    h1 = X(iw, jw)   - X(iw-1, jw);
    h2 = X(iw-1, jw) - X(iw-2, jw);
    X_den = h1*h2*(h1+h2);
    k1 = Y(iw, jw+1) - Y(iw, jw);
    k2 = Y(iw, jw+2) - Y(iw, jw+1);
    Y_den = k1*k2*(k1+k2);
    psi_xx =  (2/(h1*(h1+h2))) * psi(iw, jw) ...
            + (-2/(h1*h2))     * psi(iw-1, jw) ...
            + (2/(h2*(h1+h2))) * psi(iw-2, jw);
    psi_yy =  (2/(k1*(k1+k2))) * psi(iw, jw) ...
            + (-2/(k1*k2))     * psi(iw, jw+1) ...
            + (2/(k2*(k1+k2))) * psi(iw, jw+2);
    cx0  =  h2*(2*h1 + h2);
    cxm1 = -(h1 + h2)^2;
    cxm2 =  h1^2;
    cy0  = -k2*(2*k1 + k2);
    cyp1 =  (k1 + k2)^2;
    cyp2 = -k1^2;
    TotalDen = X_den * Y_den;
    psi_xy = ((cx0*cy0)   * psi(iw,   jw)   + (cx0*cyp1)  * psi(iw,   jw+1) + (cx0*cyp2)  * psi(iw,   jw+2) + ...
              (cxm1*cy0)  * psi(iw-1, jw)   + (cxm1*cyp1) * psi(iw-1, jw+1) + (cxm1*cyp2) * psi(iw-1, jw+2) + ...
              (cxm2*cy0)  * psi(iw-2, jw)   + (cxm2*cyp1) * psi(iw-2, jw+1) + (cxm2*cyp2) * psi(iw-2, jw+2)) / TotalDen;
    Source(iw,jw) = psi_xx*psi_yy - psi_xy^2;
end

% ---- 5c. pressure iteration (GS for omegaP=1, SOR otherwise) --------
t3 = tic;
hist_p = zeros(1, 0);
denp = denpsi;   % same -(bx+by) denominator
while err_p > tol_p && iter_p < opts.maxiter_p
    iter_p = iter_p + 1;
    p_old = p;

    for i = 2:Nx-1
        for j = 2:Ny-1
            if SolidMask(i,j) || SolidMask(i+1,j) || SolidMask(i-1,j) || ...
               SolidMask(i,j+1) || SolidMask(i,j-1)
                continue;
            end
            rhs_p = ax(i,j)*p(i-1,j) + cx(i,j)*p(i+1,j) + ...
                    ay(i,j)*p(i,j-1) + cy(i,j)*p(i,j+1) - Source(i,j);
            p_GS = rhs_p / denp(i,j);
            p(i,j) = (1 - omegaP)*p(i,j) + omegaP*p_GS;
        end
    end

    % BCs
    p(1, :)   = (B_inlet * p(2, :) - C_inlet * p(3, :)) / A_inlet;
    p(:, 1)   = (B_bottom * p(:, 2) - C_bottom * p(:, 3)) / A_bottom;
    p(:, end) = (B_top * p(:, end-1) - C_top * p(:, end-2)) / A_top;
    p(end, jj_out) = 0.0;

    % wall nodes: one-sided 3-point stencils, upsteam (x-) and up (y+)
    for k = 1:numel(iW)
        iw = iW(k); jw = jW(k);
        if iw <= 3 || jw >= Ny-3, continue; end
        if SolidMask(iw-1,jw) || SolidMask(iw-2,jw) || SolidMask(iw-3,jw) || ...
           SolidMask(iw, jw+1) || SolidMask(iw, jw+2) || SolidMask(iw, jw+3)
            continue;
        end
        dxminus1 = X(iw, jw)   - X(iw-1, jw);
        dxminus2 = X(iw-1, jw) - X(iw-2, jw);
        dxminus3 = X(iw-2, jw) - X(iw-3, jw);
        dx1 = dxminus1;
        dx2 = dxminus1 + dxminus2;
        dx3 = dxminus1 + dxminus2 + dxminus3;
        Bx = -2 * (dx2 + dx3) / (dx1 * (dx3 - dx1) * (dx2 - dx1));
        Cx =  2 * (dx1 + dx3) / (dx2 * (dx3 - dx2) * (dx2 - dx1));
        Dx = -2 * (dx1 + dx2) / (dx3 * (dx3 - dx2) * (dx3 - dx1));
        Ax = -(Bx + Cx + Dx);
        dyplus1 = Y(iw, jw+1) - Y(iw, jw);
        dyplus2 = Y(iw, jw+2) - Y(iw, jw+1);
        dyplus3 = Y(iw, jw+3) - Y(iw, jw+2);
        dy1 = dyplus1;
        dy2 = dyplus1 + dyplus2;
        dy3 = dyplus1 + dyplus2 + dyplus3;
        By = -2 * (dy2 + dy3) / (dy1 * (dy3 - dy1) * (dy2 - dy1));
        Cy =  2 * (dy1 + dy3) / (dy2 * (dy3 - dy2) * (dy2 - dy1));
        Dy = -2 * (dy1 + dy2) / (dy3 * (dy3 - dy2) * (dy3 - dy1));
        Ay = -(By + Cy + Dy);
        term_X = -(Bx * p(iw-1, jw) + Cx * p(iw-2, jw) + Dx * p(iw-3, jw));
        term_Y = -(By * p(iw, jw+1) + Cy * p(iw, jw+2) + Dy * p(iw, jw+3));
        p_GS_wall = (term_X + term_Y + Source(iw, jw)) / (Ax + Ay);
        p(iw, jw) = (1-omegaP)*p(iw, jw) + omegaP*p_GS_wall;
    end
    p(SolidMask & ~Wall) = 0.0;

    err_p = max(abs(p(:) - p_old(:)));
    if opts.record
        hist_p(end+1) = err_p; %#ok<AGROW>
    end
    if ~opts.quiet && mod(iter_p, 1000) == 0
        fprintf('Pressure Sub-Iter=%d  Residual=%.3e\n', iter_p, err_p);
        if isOctave, fflush(stdout); end
    end
end
t_p = toc(t3);
if err_p <= tol_p
    fprintf('%s (omegaP=%g): pressure system resolved in %d iterations.\n', ...
            upper(solver), omegaP, iter_p);
else
    fprintf('%s (omegaP=%g): pressure iteration cap %d reached, err=%.3e.\n', ...
            upper(solver), omegaP, opts.maxiter_p, err_p);
end
if isOctave, fflush(stdout); end

% ====================================================================
% 6. VELOCITY FIELD FROM PSI (PDF pp. 15/24-25)
%    u = dpsi/dy ,  v = -dpsi/dx  (one-sided stencils near solids)
% ====================================================================
for i = 1:Nx
    for j = 1:Ny
        if SolidMask(i,j), continue; end
        % --- dpsi/dy ---
        if j>=2 && j<=Ny-1 && ~SolidMask(i,j-1) && ~SolidMask(i,j+1)
            dym1 = Y(i,j) - Y(i,j-1); dyp1 = Y(i,j+1) - Y(i,j);
            ay1 = -dyp1 / (dym1*(dym1+dyp1)); by1 = (dyp1-dym1) / (dym1*dyp1); cy1 = dym1 / (dyp1*(dym1+dyp1));
            dpsidy = ay1*psi(i,j-1) + by1*psi(i,j) + cy1*psi(i,j+1);
        elseif j<=Ny-2 && ~SolidMask(i,j+1) && ~SolidMask(i,j+2)
            h1y = Y(i,j+1) - Y(i,j); h2y = Y(i,j+2) - Y(i,j+1);
            A = -(2*h1y + h2y) / (h1y*(h1y+h2y)); B = (h1y + h2y) / (h1y*h2y); C = -h1y / (h2y*(h1y+h2y));
            dpsidy = A*psi(i,j) + B*psi(i,j+1) + C*psi(i,j+2);
        elseif j>=3 && ~SolidMask(i,j-1) && ~SolidMask(i,j-2)
            h1y = Y(i,j) - Y(i,j-1); h2y = Y(i,j-1) - Y(i,j-2);
            A = (2*h1y + h2y) / (h1y*(h1y+h2y)); B = -(h1y + h2y) / (h1y*h2y); C = h1y / (h2y*(h1y+h2y));
            dpsidy = A*psi(i,j) + B*psi(i,j-1) + C*psi(i,j-2);
        else
            dpsidy = 0;
        end
        % --- dpsi/dx ---
        if i>=2 && i<=Nx-1 && ~SolidMask(i-1,j) && ~SolidMask(i+1,j)
            dxm1 = X(i,j) - X(i-1,j); dxp1 = X(i+1,j) - X(i,j);
            ax1 = -dxp1 / (dxm1*(dxm1+dxp1)); bx1 = (dxp1-dxm1) / (dxm1*dxp1); cx1 = dxm1 / (dxp1*(dxm1+dxp1));
            dpsidx = ax1*psi(i-1,j) + bx1*psi(i,j) + cx1*psi(i+1,j);
        elseif i<=Nx-2 && ~SolidMask(i+1,j) && ~SolidMask(i+2,j)
            h1x = X(i+1,j) - X(i,j); h2x = X(i+2,j) - X(i+1,j);
            A = -(2*h1x + h2x) / (h1x*(h1x+h2x)); B = (h1x + h2x) / (h1x*h2x); C = -h1x / (h2x*(h1x+h2x));
            dpsidx = A*psi(i,j) + B*psi(i+1,j) + C*psi(i+2,j);
        elseif i>=3 && ~SolidMask(i-1,j) && ~SolidMask(i-2,j)
            h1x = X(i,j) - X(i-1,j); h2x = X(i-1,j) - X(i-2,j);
            A = (2*h1x + h2x) / (h1x*(h1x+h2x)); B = -(h1x + h2x) / (h1x*h2x); C = h1x / (h2x*(h1x+h2x));
            dpsidx = A*psi(i,j) + B*psi(i-1,j) + C*psi(i-2,j);
        else
            dpsidx = 0;
        end
        u(i,j) =  dpsidy;
        v(i,j) = -dpsidx;
    end
end

% boundary overrides
fluidIn  = ~SolidMask(1,:);
u(1, fluidIn)  = U0;
v(1, fluidIn)  = 0.0;
fluidTop = ~SolidMask(:,Ny);
v(fluidTop, Ny) = 0.0;
fluidOut = ~SolidMask(Nx,:);
v(Nx, fluidOut) = 0.0;
fluidBot = ~SolidMask(:,1);
u(fluidBot, 1) = 0.0;
v(fluidBot, 1) = 0.0;
u(SolidMask) = 0.0;
v(SolidMask) = 0.0;

% ====================================================================
% 7. FIGURES (PDF pp. 1-4, 25-35), saved as PNGs
% ====================================================================
if opts.save_figs
    if ~exist(outdir, 'dir'), mkdir(outdir); end
    make_figures(X, Y, L, H, R, Nx, Ny, SolidMask, Wall, cylinder, ...
                 psi, zeta, p, u, v, outdir, isOctave);
end

% ====================================================================
% 8. RESULT STRUCT
% ====================================================================
res.solver      = upper(solver);
res.omega       = omega;
res.omegaP      = omegaP;
res.Nx = Nx; res.Ny = Ny;
res.Re = Re; res.tol = tol; res.tol_p = tol_p;
res.psi_zeta_iters = iteration;
res.pressure_iters = iter_p;
res.err_final   = err;
res.err_p_final = err_p;
res.t_psi = t_psi; res.t_zeta = t_zeta; res.t_p = t_p;
res.t_all = toc(tAll);
res.hist   = hist;
res.hist_p = hist_p;
res.psi = psi; res.zeta = zeta; res.p = p; res.u = u; res.v = v;
res.maxpsi = max(psi(:));
res.maxabszeta = max(abs(zeta(:)));
res.maxu = max(u(:)); res.minp = min(p(:));
end

% ======================================================================
function make_figures(X, Y, L, H, R, Nx, Ny, SolidMask, Wall, cylinder, ...
                      psi, zeta, p, u, v, outdir, isOctave)
% Reproduces the figures of the PDF (pp. 1-4 mesh, pp. 25-35 results).
tag = 0;
theta = linspace(pi/2, pi, 100);

% --- fig 1: cylinder mesh zoom (PDF p. 2) ---
tag = tag + 1; f = figure('Color','w','Position',[100 100 800 600]); %#ok<*UNRCH>
plot(X, Y, 'Color', [0 0 0], 'LineWidth', 0.5); hold on;
plot(X', Y', 'Color', [0 0 0], 'LineWidth', 0.5);
plot(L + R*cos(theta), R*sin(theta), 'b-', 'LineWidth', 2);
plot(X(Wall), Y(Wall), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
axis equal; axis([L-R-0.005 L 0 R+0.005]);
title('Cylinder mesh'); xlabel('x (m)'); ylabel('y (m)');
savepng(f, sprintf('%s/fig%02d_cylinder_mesh.png', outdir, tag), isOctave);

% --- fig 2: full domain mesh (PDF p. 4) ---
tag = tag + 1; f = figure('Color','w','Position',[100 100 800 800]);
plot(X, Y, 'Color', [0 0 0], 'LineWidth', 0.5); hold on;
plot(X', Y', 'Color', [0 0 0], 'LineWidth', 0.5);
plot(L + R*cos(theta), R*sin(theta), 'b-', 'LineWidth', 5);
plot(X(Wall), Y(Wall), 'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 3);
plot(X(cylinder), Y(cylinder), 'k.', 'MarkerSize', 6);
axis equal; axis([0 L 0 H]);
title('Full Domain Mesh'); xlabel('x (m)'); ylabel('y (m)');
savepng(f, sprintf('%s/fig%02d_full_mesh.png', outdir, tag), isOctave);

% --- profile stations (PDF p. 25) ---
[~, i5]  = min(abs(X(:,1) - 0.05));
[~, i9]  = min(abs(X(:,1) - 0.09));
[~, i10] = min(abs(X(:,1) - 0.10));
y_profile = Y(1,:);

prof = {psi, '\psi', 'Streamfunction';
        zeta, '\zeta', 'Vorticity';
        u, 'u', 'U-Velocity';
        v, 'v', 'V-Velocity';
        p, 'Pressure', 'Pressure'};
for q = 1:size(prof,1)
    tag = tag + 1; f = figure;
    plot(prof{q,1}(i5,:), y_profile, 'r-', ...
         prof{q,1}(i9,:), y_profile, 'b--', ...
         prof{q,1}(i10,:), y_profile, 'k-.', 'LineWidth', 2);
    grid on; xlabel(prof{q,2}); ylabel('y'); title(prof{q,3});
    legend('x = 5', 'x = 9', 'x = 10');
    savepng(f, sprintf('%s/fig%02d_%s_profile.png', outdir, tag, ...
            strrep(lower(prof{q,3}), ' ', '_')), isOctave);
end

theta_mesh = linspace(0, 2*pi, 100);
cx_plot = L + R*cos(theta_mesh);
cy_plot = R*sin(theta_mesh);

cont = {psi, 60, 'jet',    'Streamfunction (\psi) Contours',        'psi_contour', [];
        zeta, 100, 'turbo', 'Vorticity (\zeta) Contours',           'zeta_contour', 'pct';
        u, 60, 'jet',    'Horizontal Velocity (u) Contours',    'u_contour', [];
        v, 600, 'jet',   'Vertical Velocity (v) Contours',      'v_contour', [];
        p, 60, 'jet',    'Pressure (P) Field Contours',         'p_contour', []};
for q = 1:size(cont,1)
    tag = tag + 1; f = figure;
    contourf(X', Y', cont{q,1}', cont{q,2}, 'LineStyle', 'none');
    colorbar; colormap(get_cmap(cont{q,3}));
    hold on; fill(cx_plot, cy_plot, 'k'); hold off;
    if ~isempty(cont{q,6})
        lo = pctile(cont{q,1}(:), 1); hi = pctile(cont{q,1}(:), 99);
        caxis([lo hi]);
    end
    xlabel('x'); ylabel('y'); title(cont{q,4});
    axis equal; axis([0 L 0 H]);
    savepng(f, sprintf('%s/fig%02d_%s.png', outdir, tag, cont{q,5}), isOctave);
end
end

function savepng(f, fname, isOctave)
if isOctave
    print(f, fname, '-dpng', '-r110');
else
    print(f, fname, '-dpng', '-r110');
end
end

function cmap = get_cmap(name)
% turbo exists in MATLAB R2020b+; fall back to jet elsewhere (Octave)
if strcmpi(name, 'turbo')
    if exist('turbo', 'file') || exist('turbo', 'builtin')
        cmap = turbo(256);
    else
        cmap = jet(256);
    end
else
    cmap = feval(name, 256);
end
end

function q = pctile(v, p)
% linear-interpolation percentile (stand-in for Statistics Toolbox prctile)
v = sort(double(v(:)));
n = numel(v);
idx = 1 + (p/100)*(n-1);
lo = floor(idx); hi = ceil(idx);
q = v(lo) + (idx - lo)*(v(hi) - v(lo));
end
