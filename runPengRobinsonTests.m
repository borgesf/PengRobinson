function runPengRobinsonTests()
%RUNPENGROBINSONTESTS Check the local PR function using synthetic inputs.
%   Run in the folder containing these two functions. No toolboxes needed.
%   All test data stay in function workspaces. Output goes to the console.

    here = fileparts(mfilename('fullpath'));
    target = fullfile(here, 'computeDensityPengRobinson.m');
    assert(strcmp(pwd, here) && strcmp(which('computeDensityPengRobinson'), target), ...
        'Run in the folder containing the intended local density function.');

    % Exercise the exact pressure grid and PR calls from ExampleFluidDensities.
    % At 35 C each fluid has one admissible root for every demo pressure.
    for P = linspace(1e5, 3e7, 500)
        methane = computeDensityPengRobinson(P, 35, "ch4");
        carbon = computeDensityPengRobinson(P, 35, "co2");
        checkDemoRoot(methane, P, 190.56, 4.59e6, 0.011, 0.01604);
        checkDemoRoot(carbon, P, 304.13, 7.38e6, 0.225, 0.04401);
    end
    fprintf('PASS 1000 PR densities on the 35 C demo grid\n');

    pr = @computeDensityPengRobinson;
    [r, L] = pr(4e6, 0, "co2");
    [v, V] = pr(4e6, 0, 'co2', 'vapour');
    assert(abs(r - 919.676993594) < 1e-7 && abs(v - 126.387548507) < 1e-7);
    assert(strcmp(L.phase, 'liquid') && strcmp(L.status, 'stable'));
    assert(strcmp(V.phase, 'vapour') && strcmp(V.status, 'metastable'));
    assert(r == pr(4e6, 0, 'co2', 'liquid') && v == pr(4e6, 0, "co2", "vapor"));
    assert(L.dP_dVm < 0 && V.dP_dVm < 0 && L.Z < V.Z);
    assert(abs(L.deltaG_RT - 0.080607952055967) < 1e-12);
    assert(abs(L.deltaG_RT - (V.lnPhi - L.lnPhi)) < 1e-12);
    [r3, S] = pr(3e6, 0, 'co2', 'stable');
    [~, M] = pr(3e6, 0, 'co2', 'liquid');
    assert(abs(r3 - 78.023394168) < 1e-7 && S.deltaG_RT < 0);
    assert(strcmp(S.phase, 'vapour') && strcmp(M.status, 'metastable'));
    assert(abs(pr(3e6, -100, 'ch4') - 309.006984644) < 1e-7);
    assert(abs(pr(3e6, -100, 'ch4', 'vapour') - 63.903440995) < 1e-7);
    fprintf('PASS CO2 and CH4 stable and metastable branches\n');

    checkCoexistence("co2", 0, 3476745.2957924516, 911.898235861, 97.761731471);
    checkCoexistence("ch4", -100, 2621127.5801789902, 304.152345871, 46.190970180);
    fprintf('PASS coexistence endpoints and both sides of saturation\n');

    [~, singlePhase] = pr(1e7, 35, 'co2');
    assert(strcmp(singlePhase.phase, 'single') && isnan(singlePhase.deltaG_RT));
    mustFail(@() pr(1e7, 35, 'co2', 'liquid'), 'BranchUnavailable');
    mustFail(@() pr(1e7, 35, 'co2', 'vapour'), 'BranchUnavailable');
    assert(pr(8e6, 0, 'co2', 'liquid') == pr(8e6, 0, 'co2'));
    mustFail(@() pr(8e6, 0, 'co2', 'vapour'), 'BranchUnavailable');
    mustFail(@() pr(1e5, -100, 'ch4', 'liquid'), 'BranchUnavailable');
    spin = 4582112.310861377;
    [~, atLimit] = pr(spin, 0, 'co2');
    assert(atLimit.nearSpinodal && strcmp(atLimit.phase, 'liquid'));
    mustFail(@() pr(spin, 0, 'co2', 'vapour'), 'BranchUnavailable');
    % The rounded PR coefficients shift the critical point from nominal Tc,Pc.
    [~, nominal] = pr(7.38e6, 30.98, 'co2');
    assert(strcmp(nominal.phase, 'single'));
    mustFail(@() pr(7379451.783340716, 30.972755215260378, 'co2'), 'CriticalRegion');
    mustFail(@() pr(4589634.176380986, -82.59557152658521, 'ch4'), 'CriticalRegion');
    mustFail(@() pr(7379451.7833570475, 30.972755215360376, 'co2'), 'CriticalRegion');
    fprintf('PASS unavailable branches, spinodal and critical limits\n');

    mustFail(@() pr(0, 0, 'co2'), 'Pressure');
    mustFail(@() pr(-1, 0, 'co2'), 'Pressure');
    mustFail(@() pr(Inf, 0, 'co2'), 'Pressure');
    mustFail(@() pr([1 2], 0, 'co2'), 'Pressure');
    mustFail(@() pr(1e5, NaN, 'co2'), 'Temperature');
    mustFail(@() pr(1e5, -273.15, 'co2'), 'Temperature');
    mustFail(@() pr(1e5, 1+2i, 'co2'), 'Temperature');
    mustFail(@() pr(1e5, 0, 'air'), 'Fluid');
    mustFail(@() pr(1e5, 0, 'co2', 'maximum'), 'Phase');
    mustFail(@() pr(1e5, 0, string(missing)), 'Fluid');
    mustFail(@() pr(1e5, 0, ["ch4", "co2"]), 'Fluid');
    mustFail(@() pr(1e5, 0, "ch4", string(missing)), 'Phase');
    mustFail(@() pr(1e5, 0, "ch4", ["liquid", "vapour"]), 'Phase');
    fprintf('PASS invalid inputs and MATLAB string handling\n');
    fprintf('PENGROBINSON_TESTS_PASS\n');
end

function checkDemoRoot(rho, P, Tc, Pc, omega, mass)
    % Independent Z cubic for the single-root regression at 35 C.
    T = 308.15;
    kappa = 0.37464 + 1.54226*omega - 0.26992*omega^2;
    A = 0.45724*(Tc/T)^2*(P/Pc)*(1 + kappa*(1 - sqrt(T/Tc)))^2;
    B = 0.07780*(Tc/T)*(P/Pc);
    z = roots([1, B-1, A-3*B^2-2*B, B^2+B^3-A*B]);
    z = real(z(abs(imag(z)) < 1e-10 & real(z) > B));
    assert(isscalar(z) && abs(rho - mass*P/(z*8.314*T)) < 1e-8, ...
        'PR demo density mismatch at P = %.12g Pa, Tc = %.6g K.', P, Tc);
end

function checkCoexistence(fluid, T, P, liquid, vapour)
    pr = @computeDensityPengRobinson;
    mustFail(@() pr(P, T, fluid), 'Coexistence');
    [rl, L] = pr(P, T, fluid, "liquid");
    [rv, V] = pr(P, T, fluid, "vapour");
    assert(abs(rl - liquid) < 1e-7 && abs(rv - vapour) < 1e-7);
    assert(strcmp(L.status, 'tie') && strcmp(V.status, 'tie'));
    assert(abs(L.deltaG_RT) <= L.gibbsTolerance);
    [~, below] = pr(P - 1, T, fluid);
    [~, above] = pr(P + 1, T, fluid);
    assert(strcmp(below.phase, 'vapour') && strcmp(above.phase, 'liquid'));
end

function mustFail(call, code)
    try
        call();
    catch problem
        if strcmp(problem.identifier, ['PengRobinson:' code])
            return
        end
        rethrow(problem);
    end
    error('PengRobinsonTests:ExpectedError', 'Expected PengRobinson:%s.', code);
end
