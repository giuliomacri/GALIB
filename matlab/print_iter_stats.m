function print_iter_stats(iter, rms_vals, P_data, X_data, Q_data, laser_obs, sim_units)
% PRINT_ITER_STATS Prints the iteration summary table.
%
%   Inputs:
%       iter     : Integer, current iteration number
%       rms_vals : [rms_pre, rms_post]
%       P_data   : Cell array {P_est, P_true, P_guess} (Inertia vectors)
%       X_data   : Cell array {X_est, X_true, X_guess} (State vectors)
%       h2_data  : Vector [h2_est, h2_true, h2_guess] (Love numbers)


% Unpack settings
dist_unit = sim_units.dist;
mass_unit = sim_units.mass;

% add_h2    = settings.add_h2;

% Unpack Data
P_est = P_data{1}; P_true = P_data{2}; P_guess = P_data{3};
X_est = X_data{1}; X_true = X_data{2}; X_guess = X_data{3};
Q_est = Q_data{1}; Q_true = Q_data{2}; Q_guess = Q_data{3};

rms_OC  = rms_vals(1);
rms_new = rms_vals(2);

fprintf('\n========================= ITERATION %d =========================\n', iter);

inertia_unit = mass_unit * dist_unit^2;

unit_str_inertia = sprintf('%.1e kg*m^2', inertia_unit);

% --- Determine Units ---
unit_str = 'units';
% scale = 1;

% --- RMS Report ---
fprintf('Current O-C RMS (Pre-fit):  %.6f %s\n', rms_OC * dist_unit, unit_str);
fprintf('Predicted RMS   (Post-fit): %.6f %s\n', rms_new * dist_unit, unit_str);
fprintf('-------------------------------------------------------------------------------\n');

% --- TABLE 1: INERTIA TENSOR ---
fprintf('INERTIA TENSOR (%s)\n', unit_str_inertia);
fprintf('%-6s | %10s %10s %10s | %10s %10s %10s\n', 'Type', 'I11', 'I22', 'I33', 'I12', 'I13', 'I23');
fprintf('%s\n', repmat('-', 1, 79));

% Helper to print inertia row
print_inertia_row = @(label, P) fprintf('%-6s | %10.5f %10.5f %10.5f | %10.5f %10.5f %10.5f\n', ...
    label, P(1), P(2), P(3), P(4), P(5), P(6));

print_inertia_row('Est.',   P_est);
print_inertia_row('True',  P_true);
print_inertia_row('Guess', P_guess);
fprintf('\n');

% --- TABLE 2: STATE VECTOR ---
fprintf('STATE VECTOR (Angles [rad] | Rates [rad/h])\n');
fprintf('%-6s | %10s %10s %10s | %11s %11s %11s\n', 'Type', 'phi', 'theta', 'psi', 'dphi', 'dtheta', 'dpsi');
fprintf('%s\n', repmat('-', 1, 79));

% Helper to print state row
print_state_row = @(label, X) fprintf('%-6s | %10.6f %10.6f %10.6f | %11.4e %11.4e %11.4e\n', ...
    label, X(1), X(2), X(3), X(4), X(5), X(6));

print_state_row('Est.',   X_est);
print_state_row('True',  X_true);
print_state_row('Guess', X_guess);
fprintf('\n');

% --- TABLE 3: PARAMETERS & RATIOS ---
fprintf('AUXILIARY PARAMETERS\n');

fprintf('%-6s | %10s | %10s | %10s %10s\n', 'Type', 'k_damp', 'h2', 'Ratio A/C', 'Ratio B/C');
sep_len = 79;

fprintf('%s\n', repmat('-', 1, sep_len));

% Logic to print the last table rows
print_aux_row = @(label, Q, P) ...
    fprintf_aux_row(label, P(7), Q, P(1)/P(3), P(2)/P(3));

print_aux_row('Est.',   Q_est,   P_est);
print_aux_row('True',  Q_true,  P_true);
print_aux_row('Guess', Q_guess, P_guess);

fprintf('\n');
end

function fprintf_aux_row(label, k_damp, h2, rac, rbc)
    fprintf('%-6s | %10.6f | %10.6f | %10.6f %10.6f\n', label, k_damp, h2, rac, rbc);
end