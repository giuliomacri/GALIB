%% Load Lunar Gravity model
% Gravity coefficients indexing: C_nm = C(n+1,m+1), S_nm = S(n+1,m+1)
% Check index consistency with stokes2inertia.m

function [M_kg, R_km, C_out, S_out, C_nd] = load_gravity_model(body_str, type_out)

if nargin < 2 
    type_out = 'unnormalized';
end

% Gravitational constant in [km^3 kg^-1 s^-2]
Gconst = Gconst_new_units(1, 1e3, 1);

% Initialize to 6x6, overwritten by load_sha
n_max = 6; m_max = 6;
C = zeros(n_max, m_max); % Size adjusted for 1-based indexing
S = zeros(n_max, m_max); % Size adjusted for 1-based indexing


if strcmp(body_str,'io')

    type = 'unnormalized';

    J2 = 1859.5e-6;
    C22 = 558.8e-6;

    C(3,1) = -J2;
    C(3,3)  = C22;

    C_nd = 0.378;

elseif strcmp(body_str,'europa')

    type = 'unnormalized';

    J2 = 435.5e-6;
    C22 = 131.5e-6;

    C(3,1) = -J2;
    C(3,3)  = C22;

    C_nd = 0.346;

elseif strcmp(body_str,'ganymede')

    type = 'unnormalized';

    J2 = 127.53e-6;
    C22 = 38.26e-6;

    C(3,1) = -J2;
    C(3,3)  = C22;

    C_nd = 0.312;

elseif strcmp(body_str,'callisto')

    type = 'unnormalized';

    J2 = 32.7e-6;
    C22 = 10.2e-6;

    C(3,1) = -J2;
    C(3,3)  = C22;

    C_nd = 0.354;

end

% ===== TESTING OVERRIDE for C/MR^2 ==================================
% Sweep the normalised polar moment without editing this file. Type this in
% the MATLAB Command Window (not in a script), then run MAIN_TRIBITES:
%
%     setenv('TRIBITES_CND_OVERRIDE','0.35')     % then: MAIN_TRIBITES
%     setenv('TRIBITES_CND_OVERRIDE','0.43')     % then: MAIN_TRIBITES
%     setenv('TRIBITES_CND_OVERRIDE','')         % back to the published value
%
% Why an environment variable and not a global: MAIN_TRIBITES.m line 7 runs
% "clear all", which destroys globals. getenv/setenv live outside the MATLAB
% workspace, so they survive it. You never declare TRIBITES_CND_OVERRIDE
% anywhere -- getenv returns '' when it has never been set, and that empty
% string is the signal to use the published value below.
%
% Changing C/MR^2 shifts I11, I22 and I33 by the SAME additive amount and
% leaves C20 and C22 untouched, so it moves the solution along exactly the
% direction param_mode 2 estimates. That makes it a valid recovery test:
% start from several values, see whether they land on the same place.
%
% It applies to whichever body is loading, so use one body at a time. It also
% moves the a priori MEAN, so set apriori_diagnostic_loose = true in
% MAIN_TRIBITES.m for these runs or the prior just pins each run where it
% started.
cnd_env = getenv('TRIBITES_CND_OVERRIDE');
if ~isempty(cnd_env)
    cnd_val = str2double(cnd_env);
    if isfinite(cnd_val) && cnd_val > 0
        fprintf(['  > [OVERRIDE] C/MR^2 for %s: %.6f -> %.6f ' ...
                 '(setenv TRIBITES_CND_OVERRIDE)\n'], body_str, C_nd, cnd_val);
        C_nd = cnd_val;
    else
        warning(['TRIBITES_CND_OVERRIDE = "%s" is not a positive number. ' ...
                 'Ignored; using the published C/MR^2 = %.6f.'], cnd_env, C_nd);
    end
end
% ====================================================================

% Check if GM/R were loaded from model before overwriting from ephemeris data
if ~exist('GM', 'var') || ~exist('R_km', 'var')
    [M_kg, R_km] = constants_ephemeris(body_str, 1, 1e3);
    % GM  = M_kg * Gconst;
end



switch type
    case 'normalized'
        C_norm = C;
        S_norm = S;
        [C_unnorm, S_unnorm] = normalize_stokes(C_norm, S_norm, 'unnormalize');
    case 'unnormalized'
        C_unnorm = C;
        S_unnorm = S;
        [C_norm, S_norm] = normalize_stokes(C_unnorm, S_unnorm, 'normalize');
end


switch type_out
    case 'normalized'
        C_out = C_norm;
        S_out = S_norm;
    case 'unnormalized'
        C_out = C_unnorm;
        S_out = S_unnorm;
end

end


function [C_out, S_out] = normalize_stokes(C_in, S_in, mode)
%NORMALIZE_STOKES Converts between unnormalized and fully normalized Stokes coefficients.
%
% [C_out, S_out] = normalize_stokes(C_in, S_in, mode)
%
% Inputs:
%   C_in, S_in - input coefficient matrices (degree+1 x degree+1)
%   mode       - 'normalize' or 'unnormalize'
%
% Outputs:
%   C_out, S_out - transformed coefficient matrices (same size)
%
% Note:
%   Uses full (4π) normalization convention. See: https://ssd.jpl.nasa.gov/doc/lunar_cmd_2005_jpl_d32296.pdf

    arguments
        C_in (:,:) double
        S_in (:,:) double
        mode (1,:) char {mustBeMember(mode, {'normalize','unnormalize'})}
    end

    if nargin < 3
        mode = 'normalize';
    end

    Nmax = size(C_in, 1) - 1;
    C_out = zeros(size(C_in));
    S_out = zeros(size(S_in));

    for l = 0:Nmax
        for m = 0:l
            norm_factor = sqrt(factorial(l + m) / (factorial(l - m) * (2*l + 1) * (2 - kroneckerDelta(0,m))));

            switch mode
                case 'normalize'
                    C_out(l+1, m+1) = C_in(l+1, m+1) * norm_factor;
                    S_out(l+1, m+1) = S_in(l+1, m+1) * norm_factor;
                case 'unnormalize'
                    C_out(l+1, m+1) = C_in(l+1, m+1) / norm_factor;
                    S_out(l+1, m+1) = S_in(l+1, m+1) / norm_factor;
            end
        end
    end
end


function d = kroneckerDelta(i, j)
%KRONECKERDELTA Returns 1 if i == j, 0 otherwise
    d = double(i == j);
end
