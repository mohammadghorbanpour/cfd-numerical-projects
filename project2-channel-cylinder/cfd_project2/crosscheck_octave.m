%CROSSCHECK_OCTAVE  Bitwise cross-check of project2.m against the Python port.
%
% Runs project2.m exactly as printed in the PDF (SOR, omega=1.2, relaxed
% Thom wall vorticity) for 60 outer iterations from a fresh start, then
% saves psi/zeta/hist for element-by-element comparison with
% crosscheck_py.npz produced by:  python3 port_p2.py crosscheck 60

r = project2('SOR', 1.2, 1.6, 'results_cross', ...
             struct('maxiter', 60, 'maxiter_p', 0, 'save_figs', false, ...
                    'record', true, 'quiet', true));

psi   = r.psi;
zeta  = r.zeta;
hist60 = r.hist(1:60);
save('-v7', 'crosscheck_oct.mat', 'psi', 'zeta', 'hist60');
fprintf('crosscheck saved: hist60(end) = %.6e\n', hist60(end));
