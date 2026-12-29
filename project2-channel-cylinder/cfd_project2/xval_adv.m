% Cross-validation driver: every solver with small caps, save fields
addpath(pwd);
for s = {'GS','SLOR','ADI','MG'}
    sv = s{1};
    o = struct('maxiter', 20, 'maxiter_p', 30, 'quiet', true);
    switch sv
        case 'SLOR', o.omega = 1.7;
        case 'ADI',  o.rho = 1e7;
        case 'MG',   o.nu1 = 2; o.nu2 = 2;
    end
    res = project2_adv(sv, o);
    save(sprintf('xval_%s.mat', lower(sv)), 'res', '-v7');
    fprintf('=== %s done: it=%d itp=%d\n', sv, res.iters, res.iters_p);
    fflush(stdout);
end
