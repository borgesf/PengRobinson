function [rho, info] = computeDensityPengRobinson(P, T_Celsius, fluid, phase)
%COMPUTEDENSITYPENGROBINSON Pure-fluid Peng-Robinson density in kg/m^3.
%   RHO = computeDensityPengRobinson(P, T_Celsius, FLUID) selects the
%   minimum Gibbs energy among the mechanically stable fluid branches.
%   P is absolute pressure in Pa. FLUID is 'co2' or 'ch4'.
%   PHASE is optional. 'stable' is the default. 'liquid' or 'vapour'
%   ('vapor' also accepted) explicitly requests a branch, which can be
%   metastable. A missing or indistinguishable branch raises an error.
%   At a numerical Gibbs tie the default raises PengRobinson:Coexistence.
%   Ask for each endpoint explicitly. P,T alone cannot fix bulk density.
%   [RHO, INFO] also reports the selected branch, stability, Z, ln(phi),
%   slope, liquid/vapour densities and Gibbs comparison when applicable.
%   No solid phase, mixtures, volume shift or vapour quality are modelled.
%
%   Based on Filipe Borges (2023), public revision 95b631c70b4c53b06d1583d7379721536bffe736.
%   D.-Y. Peng and D. B. Robinson (1976), doi:10.1021/i160057a011.
%   I. H. Bell and U. K. Deiters (2021), doi:10.1021/acs.iecr.1c00847.

    narginchk(3,4);
    if nargin < 4, phase = 'stable'; end
    if ~finiteScalar(P) || P <= 0
        error('PengRobinson:Pressure','P must be a finite real scalar > 0 Pa.');
    end
    if ~finiteScalar(T_Celsius) || double(T_Celsius) <= -273.15
        error('PengRobinson:Temperature','Require finite scalar T_Celsius > -273.15.');
    end
    P = double(P);
    T = double(T_Celsius) + 273.15;
    fluid = optionText(fluid);
    phase = optionText(phase);
    if strcmp(phase,'vapor'), phase = 'vapour'; end
    if ~any(strcmp(phase,{'stable','liquid','vapour'}))
        error('PengRobinson:Phase','Choose stable, liquid, or vapour.');
    end

    % Original coefficients and molar masses. No refitting.
    R = 8.314; % J/(mol K)
    switch fluid
        case 'ch4'
            Tc = 190.56; Pc = 4.59e6; omega = 0.011; Mw = 0.01604;
        case 'co2'
            Tc = 304.13; Pc = 7.38e6; omega = 0.225; Mw = 0.04401;
        otherwise
            error('PengRobinson:Fluid','Choose ch4 or co2.');
    end
    a = 0.45724 * (R^2 * Tc^2) / Pc;
    b = 0.07780 * R * Tc / Pc;
    alpha = (1 + (0.37464 + 1.54226 * omega - 0.26992 * omega^2) * (1 - sqrt(T / Tc)))^2;
    K = (a * alpha) / (b * R * T);   % A/B
    B = b * P / (R * T);
    if ~isfinite(K) || ~isfinite(B) || B < realmin || 1/(1+B) < 32*eps
        error('PengRobinson:NumericalRange','Reduced parameters are outside double precision.');
    end

    % x=b/Vm lies in (0,1), equivalent to Z>B. Increasing reduced pressure
    % p(x) means dP/dVm < 0. Bracket only on these monotone intervals.
    [x, names, nearSpinodal] = branches(K,B);
    Z = B ./ x;
    rhoAll = (Mw/b) * x;
    s = sqrt(2);
    lnPhi = Z - 1 - log(Z) - log1p(-x) ...
        - (K/(2*s)) * log1p(2*s*x ./ (1+(1-s)*x));
    slope = 1./(1-x).^2 - 2*K*x.*(1+x)./(1+x.*(2-x)).^2;
    if any(~isfinite(lnPhi) | ~isfinite(rhoAll) | rhoAll <= 0 | Z <= B | slope <= 0)
        error('PengRobinson:UnresolvedRoot','No reliable physical root on a required branch.');
    end

    dP_dVm = -R*T*(x/b).^2.*slope;
    if any(~isfinite(dP_dVm) | dP_dVm >= 0)
        error('PengRobinson:NumericalRange','Mechanical slope is outside double precision.');
    end

    % Scale the derivative by the repulsive term. Flat isotherms can
    % pass a pressure residual test yet have poorly resolved density.
    stiffness = slope.*(1-x).^2;
    if any(stiffness < 8*eps/1e-6)
        error('PengRobinson:CriticalRegion', ...
            'The isotherm is too flat to resolve density reliably in double precision.');
    end

    deltaG = NaN; tolerance = NaN; winner = 1;
    if numel(x) == 2
        % Vapour first. Evaluate ln(phi_v)-ln(phi_l) as log ratios.
        % Each term shrinks with the root spacing near the critical point.
        v = x(1); l = x(2); dx = l-v;
        dZ = Z(1)*(dx/l);
        dLog = log1p(dx/(v*(1-l)));
        dAttr = K/(2*s)*log1p(2*s*dx/((1+(1-s)*l)*(1+(1+s)*v)));
        deltaG = (dZ-dLog) + dAttr;    % (G_v - G_l)/(R*T)
        tolerance = 64*eps*(abs(dZ)+abs(dLog)+abs(dAttr));
        if ~isfinite(deltaG) || dx <= 0
            error('PengRobinson:UnresolvedRoot','Gibbs comparison is ill-conditioned.');
        elseif abs(deltaG) <= tolerance
            winner = 0;
        elseif deltaG > 0
            winner = 2;
        end
    end

    if strcmp(phase,'stable')
        if winner == 0
            error('PengRobinson:Coexistence', ...
                'Gibbs tie within numerical tolerance. Request liquid and vapour separately.');
        end
        k = winner;
    else
        k = find(strcmp(phase,names),1);
        if isempty(k)
            error('PengRobinson:BranchUnavailable', ...
                'No distinct, mechanically stable %s branch at this state.',phase);
        end
    end
    rho = rhoAll(k);
    if nargout > 1
        status = 'stable';
        if winner == 0
            status = 'tie';
        elseif k ~= winner
            status = 'metastable';
        end
        info = struct('phase',names{k},'status',status,'Z',Z(k),'lnPhi',lnPhi(k), ...
            'dP_dVm',dP_dVm(k),'scaledSlope',stiffness(k),'deltaG_RT',deltaG, ...
            'gibbsTolerance',tolerance,'nearSpinodal',nearSpinodal, ...
            'liquidDensity',NaN,'vapourDensity',NaN);
        if strcmp(names{1},'vapour'), info.vapourDensity = rhoAll(1); end
        if strcmp(names{end},'liquid'), info.liquidDensity = rhoAll(end); end
    end
end

function ok = finiteScalar(value)
    ok = isnumeric(value) && isreal(value) && isscalar(value) && isfinite(value);
end

function name = optionText(value)
    if isstring(value) && isscalar(value) && ~ismissing(value)
        value = char(value);
    end
    if ischar(value) && isrow(value)
        name = value;
    else
        name = '';
    end
end

function [x,names,near] = branches(K,B)
    % The minimum of H(x)=[1+2x-x^2]^2/[2x(1+x)(1-x)^2] occurs
    % at the positive root of 1-3x-3x^2-3x^3=0. p'(x) has sign H-K.
    xc = 0.25307658654159946227;
    Kc = 5.877359948604402952;
    near = false;
    if K <= Kc + 64*eps*Kc
        % Rounded a and b shift the critical point away from nominal Tc,Pc.
        if abs(K-Kc) <= 64*eps*Kc && abs(reducedPressure(xc,K)-B) <= 64*eps
            error('PengRobinson:CriticalRegion','Critical root unresolved at double precision.');
        end
        x = solveBranch(0,1,K,B);
        names = {'single'};
        return
    end

    % Locate both spinodals. Their pressures can have either sign.
    xv = turningPoint(0,xc,K,true);
    xl = turningPoint(xc,1,K,false);
    upper = reducedPressure(xv,K);
    lower = reducedPressure(xl,K);
    tv = 64*eps*max(B,xv/(1-xv));
    tl = 64*eps*max(B,xl/(1-xl));
    near = abs(B-upper) <= tv || abs(B-lower) <= tl;
    if upper-lower <= 8*max(tv,tl) && B <= upper+tv && B >= lower-tl
        error('PengRobinson:CriticalRegion','Spinodal pressures cannot be separated reliably.');
    end
    x = []; names = {};
    if B < upper-tv
        x = solveBranch(0,xv,K,B);
        names = {'vapour'};
    end
    if B > lower+tl
        x(end+1) = solveBranch(xl,1,K,B);
        names{end+1} = 'liquid';
    end
    if isempty(x)
        error('PengRobinson:CriticalRegion','No distinct branch resolved near criticality.');
    end
end

function x = turningPoint(lo,hi,K,left)
    for it = 1:64
        x = lo + (hi-lo)/2;
        if x == lo || x == hi, break; end
        pos = (1+x*(2-x))^2 > 2*K*x*(1+x)*(1-x)^2;
        if pos == left, lo = x; else, hi = x; end
    end
end

function x = solveBranch(lo,hi,K,B)
    % Scale the bracket to the ideal-gas limit even at very small B.
    if lo == 0 && 2*B < hi && reducedPressure(2*B,K) >= B
        hi = 2*B;
    end
    for it = 1:64
        x = lo + (hi-lo)/2;
        if x == lo || x == hi, break; end
        if reducedPressure(x,K) < B, lo = x; else, hi = x; end
    end
    if x <= 0 || x >= 1 || abs(reducedPressure(x,K)-B) > 256*eps*max(B,x/(1-x))
        error('PengRobinson:UnresolvedRoot','Reduced pressure failed the residual check.');
    end
end

function p = reducedPressure(x,K)
    p = x/(1-x) - K*x*x/(1+x*(2-x));
end
