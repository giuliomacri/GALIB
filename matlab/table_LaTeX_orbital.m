function [sigma_phi_linear, sigma_psi_linear, sigma_Omega_linear, ...
          sigma_u_linear, sigma_varpi_linear, sigma_lambda_linear] = ...
    table_LaTeX_orbital(tspan_new, XX_K2B, Omega_eph_K, u_eph_K, ...
                       varpi_eph_K, lambda_eph_K, satellite_str, time_unit)

% time_unit = seconds per model time unit

sec_per_day  = 86400;


% -------------------------------------------------------------------------
% Linear fits (slopes are in rad / time_unit)
% -------------------------------------------------------------------------
poly_lin_varphi_prime = polyfit(tspan_new, XX_K2B(:,1)', 1);
poly_lin_theta_prime  = polyfit(tspan_new, XX_K2B(:,2)', 1);
poly_lin_psi_prime    = polyfit(tspan_new, XX_K2B(:,3)', 1);
poly_lin_Omega        = polyfit(tspan_new, Omega_eph_K', 1);
poly_lin_u            = polyfit(tspan_new, u_eph_K', 1);
poly_lin_varpi        = polyfit(tspan_new, varpi_eph_K', 1);
poly_lin_lambda       = polyfit(tspan_new, lambda_eph_K', 1);

% -------------------------------------------------------------------------
% Frequencies: cycles per time_unit
% -------------------------------------------------------------------------
sigma_phi_linear   = abs(poly_lin_varphi_prime(1))/ (2*pi);
sigma_psi_linear   = abs(poly_lin_psi_prime(1))   / (2*pi);
sigma_Omega_linear = abs(poly_lin_Omega(1))       / (2*pi);
sigma_u_linear     = abs(poly_lin_u(1))           / (2*pi);
sigma_varpi_linear = abs(poly_lin_varpi(1))       / (2*pi);
sigma_lambda_linear= abs(poly_lin_lambda(1))      / (2*pi);

% -------------------------------------------------------------------------
% Frequencies: cycles per second
% -------------------------------------------------------------------------
sigma_phi_linear_s   = abs(poly_lin_varphi_prime(1))/ (2*pi) / time_unit;
sigma_psi_linear_s   = abs(poly_lin_psi_prime(1))   / (2*pi) / time_unit;
sigma_Omega_linear_s = abs(poly_lin_Omega(1))       / (2*pi) / time_unit;
sigma_u_linear_s     = abs(poly_lin_u(1))           / (2*pi) / time_unit;
sigma_varpi_linear_s = abs(poly_lin_varpi(1))       / (2*pi) / time_unit;
sigma_lambda_linear_s= abs(poly_lin_lambda(1))      / (2*pi) / time_unit;

% -------------------------------------------------------------------------
% Convert to cycles per day
% -------------------------------------------------------------------------
sigma_phi_d    = sigma_phi_linear_s   * sec_per_day;
sigma_psi_d    = sigma_psi_linear_s   * sec_per_day;
sigma_Omega_d  = sigma_Omega_linear_s * sec_per_day;
sigma_u_d      = sigma_u_linear_s     * sec_per_day;
sigma_varpi_d  = sigma_varpi_linear_s * sec_per_day;
sigma_lambda_d = sigma_lambda_linear_s* sec_per_day;

% -------------------------------------------------------------------------
% Periods in days
% -------------------------------------------------------------------------
T_phi_d    = 1 / sigma_phi_d;
T_psi_d    = 1 / sigma_psi_d;
T_Omega_d  = 1 / sigma_Omega_d;
T_u_d      = 1 / sigma_u_d;
T_varpi_d  = 1 / sigma_varpi_d;
T_lambda_d = 1 / sigma_lambda_d;

% -------------------------------------------------------------------------
% Output
% -------------------------------------------------------------------------
fprintf('--- Orbital parameters --------------------------------------------\n')
fprintf('\\nu_{linear,varphi_prime} = %e day^-1, T = %f days = %f years\n', ...
     sigma_phi_d, T_phi_d, T_phi_d/365.25)
fprintf('\\nu_{linear,psi_prime}    = %e day^-1, T = %f days = %f years\n', ...
     sigma_psi_d, T_psi_d, T_psi_d/365.25)
fprintf('\\nu_{linear,Omega}        = %e day^-1, T = %f days = %f years\n', ...
     sigma_Omega_d, T_Omega_d, T_Omega_d/365.25)
fprintf('\\nu_{linear,u}            = %e day^-1, T = %f days = %f years\n', ...
     sigma_u_d, T_u_d, T_u_d/365.25)
fprintf('\\nu_{linear,varpi}        = %e day^-1, T = %f days = %f years\n', ...
     sigma_varpi_d, T_varpi_d, T_varpi_d/365.25)
fprintf('\\nu_{linear,lambda}       = %e day^-1, T = %f days = %f years\n', ...
     sigma_lambda_d, T_lambda_d, T_lambda_d/365.25)
fprintf('------------------------------------------------------------------\n')

% -------------------------------------------------------------------------
% LaTeX table line
% -------------------------------------------------------------------------
breakline = '\\';
fprintf('%% Main periods in days of the orbital quantities for %s\n', satellite_str);
fprintf('%-8s & $%10.4f$ & $%10.4f$ & $%10.4f$ %s \n', ...
    [upper(satellite_str(1)), lower(satellite_str(2:end))], ...
    T_Omega_d, T_varpi_d, T_lambda_d, breakline);

end