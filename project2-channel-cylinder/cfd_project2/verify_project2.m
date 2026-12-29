%VERIFY_PROJECT2  Full verification driver for Project 2 (run in MATLAB).
%
%  Reproduces and cross-checks every solver number printed in the project
%  PDF.  Key findings established during verification (see README.md):
%
%   F1. The psi-zeta history printed on PDF p.19 under "SOR Iteration"
%       (28206 iterations) matches an omega = 1.0 (Gauss-Seidel) run
%       EXACTLY at every 1000-iteration checkpoint -> it was produced by
%       omega = 1, not omega = 1.2.
%   F2. SOR exactly as printed (omega = 1.2 on the psi sweep, zeta sweep
%       and Thom wall vorticity) DIVERGES (~iteration 3400).
%       Over-relaxing any single part (psi-only, zeta-only) is also
%       unstable except omega_zeta <= ~1.05 (only 5% faster).
%   F3. The pressure Poisson solve is where SOR really helps:
%       omegaP = 1.6 -> 14604 iterations vs 29005 for GS (~2x speedup).
%   F4. The "GS resolved in 1 iteration" line in the PDF is an artifact
%       of running GS on already-converged fields (workspace reuse).
%
%  Expected runtime: ~1-2 minutes in MATLAB (JIT-compiled loops).
%  In GNU Octave (no JIT) the full run takes hours - the script then
%  performs only the short cross-check unless you set FORCE_FULL = true.
%
%  Requires project2.m in the same folder.  Figures are saved to
%  results_matlab/ when RUN_FIGURES = true.

clear; clc;
FORCE_FULL = true;      % auto-limited to cross-check in Octave
RUN_FIGURES = true;

isOctave = exist('OCTAVE_VERSION', 'builtin') == 5;
if isOctave
    try, __vm_enable__(1); catch, end %#ok<TRYNC>  % enable JIT if available
    if isempty(getenv('DISPLAY')), set(0, 'defaultfigurevisible', 'off'); end
    if FORCE_FULL
        warning('Octave without JIT: the full run may take hours. In MATLAB it is ~1 min.');
    end
end

% reference numbers from the PDF --------------------------------------
ref.psi_iters_GS   = 28206;   % p.19 (labelled SOR, actually omega=1, see F1)
ref.gs_p_iters     = 29005;   % p.14
ref.sor_p_iters    = 14604;   % p.23

fprintf('=== Part 1: 60-iteration bitwise cross-check (solver fidelity) ===\n');
r60 = project2('SOR', 1.2, 1.6, 'results_cross', ...
              struct('maxiter', 60, 'maxiter_p', 0, 'save_figs', false, ...
                     'record', true, 'quiet', true));
fprintf('psi-zeta err after 60 SOR(1.2) iterations: %.6e\n', r60.err_final);
fprintf('(reference value from the verified port:  1.057109e+03)\n\n');

fprintf('=== Part 2: SOR omega = 1.2 as printed in the PDF ===\n');
try
    project2('SOR', 1.2, 1.6, '', ...
             struct('maxiter', 20000, 'maxiter_p', 0, 'save_figs', false, 'quiet', true));
    fprintf('unexpectedly converged - please re-examine!\n');
catch err
    fprintf('DIVERGED as expected: %s\n\n', err.message);
end

fprintf('=== Part 3: omega = 1 (the run behind the PDF numbers) ===\n');
rGS = project2('GS', 1.0, 1.0, 'results_matlab', ...
               struct('maxiter', 60000, 'maxiter_p', 60000, ...
                      'save_figs', RUN_FIGURES, 'quiet', false));
% pressure SOR(1.6) on the same psi-zeta solution (PDF's SOR-pressure setup)
rP = project2('GS+SORp', 1.0, 1.6, '', ...
              struct('maxiter', 0, 'maxiter_p', 60000, 'save_figs', false, ...
                     'quiet', true, 'psi_zeta', {{rGS.psi, rGS.zeta}}));

fprintf('\n=================== PDF CROSS-CHECK =======================\n');
fprintf('%-42s %12s %12s %8s\n', 'quantity', 'PDF', 'this run', 'match');
ok1 = rGS.psi_zeta_iters == ref.psi_iters_GS;
ok2 = abs(rGS.pressure_iters - ref.gs_p_iters) <= 5;
ok3 = rP.pressure_iters == ref.sor_p_iters;
fprintf('%-42s %12d %12d %8s\n', 'psi-zeta iterations (omega=1)', ...
        ref.psi_iters_GS, rGS.psi_zeta_iters, iff(ok1, 'YES', 'no'));
fprintf('%-42s %12d %12d %8s\n', 'GS pressure iterations', ...
        ref.gs_p_iters, rGS.pressure_iters, iff(ok2, 'YES', 'no'));
fprintf('%-42s %12d %12d %8s\n', 'SOR(1.6) pressure iterations', ...
        ref.sor_p_iters, rP.pressure_iters, iff(ok3, 'YES', 'no'));
fprintf('\nSolution diagnostics: max psi = %.6f, max|zeta| = %.1f, ', ...
        max(rGS.psi(:)), max(abs(rGS.zeta(:))));
fprintf('max u = %.4f, min p = %.4f\n', max(rGS.u(:)), min(rGS.p(:)));
if RUN_FIGURES
    fprintf('Figures saved to results_matlab/.\n');
end

function out = iff(c, a, b)
if c, out = a; else, out = b; end
end
