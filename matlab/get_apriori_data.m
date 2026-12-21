function [P0, P0_solve, P0_consider] = get_apriori_data(mask_solve, mask_consider, all_var_names, I_field, time_unit, opts)

% OPTS (optional struct) lets one body override the default a priori sigmas
% without changing them for anything else. Omit it, or leave a field empty,
% and the historical behaviour is reproduced exactly -- which is what every
% non-Mercury run does.
%   opts.sigma_inertia_pmi : sigma on each principal moment [units of I_field]
%   opts.sigma_h2          : sigma on the Love number h2    [dimensionless]
if nargin < 6 || isempty(opts), opts = struct(); end

% 1. Define Sigmas (Uncertainties) consistent with your units
% -----------------------------------------------------------
nvars = length(all_var_names);

% Angles (rad)
sigma_euler = 1e-4 * deg2rad(1);

% Rates (rad/time_unit)
day2tu = 86400 / time_unit;
sigma_deuler = 1e-6 * (deg2rad(1) / day2tu);

% Inertia Moments
sigma_inertia_pmi = 1     * I_field(3,3);   % default: 100% of (2/5)MR^2
if isfield(opts, 'sigma_inertia_pmi') && ~isempty(opts.sigma_inertia_pmi)
    sigma_inertia_pmi = opts.sigma_inertia_pmi;
end
sigma_inertia_off = 1e-7  * I_field(3,3);
sigma_k_damping   = 1e-10 * I_field(3,3) / time_unit;

% Love number
sigma_h2 = 1;
if isfield(opts, 'sigma_h2') && ~isempty(opts.sigma_h2)
    sigma_h2 = opts.sigma_h2;
end

% 2. Build the Full Sigma Vector (14x1)
% -----------------------------------------------------------
sigma_vec = zeros(nvars, 1);
sigma_vec(1:3)   = sigma_euler;
sigma_vec(4:6)   = sigma_deuler;
sigma_vec(7:9)   = sigma_inertia_pmi;
sigma_vec(10:12) = sigma_inertia_off;
sigma_vec(13)    = sigma_k_damping;
sigma_vec(14)    = sigma_h2;

% 3. Build Full Covariance Matrix P0 First
% -----------------------------------------------------------
% Start with a purely diagonal matrix
P0 = diag(sigma_vec.^2);

% Define the correlation coefficient (0.0 to 1.0)
% 0.99 means 99% correlated (strongly correlated)
rho_pmi = 0.9999;

% Calculate the covariance terms: Cov(X,Y) = rho * sigma_X * sigma_Y
cov_AB = rho_pmi * sigma_vec(7) * sigma_vec(8);
cov_AC = rho_pmi * sigma_vec(7) * sigma_vec(9);
cov_BC = rho_pmi * sigma_vec(8) * sigma_vec(9);

% Inject symmetrically into the off-diagonals for I11, I22, I33
P0(7,8) = cov_AB; P0(8,7) = cov_AB;
P0(7,9) = cov_AC; P0(9,7) = cov_AC;
P0(8,9) = cov_BC; P0(9,8) = cov_BC;

% 4. Extract Sub-matrices for Solve and Consider
% -----------------------------------------------------------
% Slicing the full P0 matrix with the masks ensures that if
% I11, I22, or I33 are in the solve/consider lists, their
% correlations are automatically carried over.
P0_solve    = P0(mask_solve, mask_solve);
P0_consider = P0(mask_consider, mask_consider);

end


%{
    function [P0, P0_solve, P0_consider] = get_apriori_data(mask_solve, mask_consider, all_var_names, I_field, time_unit)
    % 1. Define Sigmas (Uncertainties) consistent with your units
    % -----------------------------------------------------------

    % Total number of parameters (X + P + Q)
    nvars = length(all_var_names);

    % Angles (rad)
    sigma_euler = 1e-4 * deg2rad(1); % 1e-6 deg
    
    % Rates (rad/time_unit)
    % Convert deg/day -> rad/sec -> rad/time_unit
    day2tu = 86400 / time_unit; 
    sigma_deuler = 1e-6 * (deg2rad(1) / day2tu); %1e-6 deg/day
    
    % Inertia Moments (mass_unit * dist_unit^2)

    % Assume 1% uncertainty of the largest moment in P_mantle
    sigma_inertia_pmi = 1     * I_field(3,3); %MoI known within 10%
    sigma_inertia_off = 1e-7  * I_field(3,3); %off diagonaluncertainty
    sigma_k_damping   = 1e-10 * I_field(3,3) / time_unit; % k_damping


    
    % Love number (dimensionless)
    sigma_h2 = 1;

    % 2. Build the Full Sigma Vector (13x1)
    % -----------------------------------------------------------
    % Order: [phi, theta, psi, dphi, dtheta, dpsi, I11, I22, I33, I12, I13, I23, h2]
    sigma_vec = zeros(nvars, 1);
    
    sigma_vec(1:3)   = sigma_euler;   % Angles
    sigma_vec(4:6)   = sigma_deuler;  % Rates
    sigma_vec(7:9)   = sigma_inertia_pmi; % Inertias
    sigma_vec(10:12) = sigma_inertia_off; % Inertias
    sigma_vec(13)    = sigma_k_damping; % k_damp
    sigma_vec(14)    = sigma_h2;      % Love number

    % 3. Filter for Active Variables
    % -----------------------------------------------------------
    sigma_solve    = sigma_vec(mask_solve);
    sigma_consider = sigma_vec(mask_consider);

    % 4. Create a priori covariance matrix for solve and consider parameters
    % -----------------------------------------------------------
    P0_solve    = diag(sigma_solve.^2);
    P0_consider = diag(sigma_consider.^2);
    P0          = diag(sigma_vec.^2);
    

    end
%}