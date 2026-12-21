function fig_lib_tile_fits = plot_libration_fits( ...
    tspan_y_new, ...
    rho_lib, rho_lsfit, rho_truncated, ...
    Isigma_lib, Isigma_lsfit, Isigma_truncated, ...
    tau_lib, tau_lsfit, tau_truncated, ...
    dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff, ...
    amp_unit, time_unit, colors, lw_main, ...
    filename_lib_tile, wcm_half, hcm_half_2, fontsize, ...
    sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d)

% -------------------------
% 1. SETUP & INTELLIGENT LIMITS
% -------------------------
day2tu = 24 * 3600 / time_unit;

% =========================================================================
% SAFETY: ALIGN ARRAY LENGTHS TO PREVENT DIMENSION ERRORS
% =========================================================================
% Find the absolute minimum length among all passed arrays
min_len = min([length(tspan_y_new), length(rho_lib), length(rho_lsfit), length(rho_truncated), ...
    length(Isigma_lib), length(Isigma_lsfit), length(Isigma_truncated), ...
    length(tau_lib), length(tau_lsfit), length(tau_truncated)]);

% Truncate everything to this exact minimum length
tspan_y_new = tspan_y_new(1:min_len);
rho_lib = rho_lib(1:min_len);
rho_lsfit = rho_lsfit(1:min_len);
rho_truncated = rho_truncated(1:min_len);
Isigma_lib = Isigma_lib(1:min_len);
Isigma_lsfit = Isigma_lsfit(1:min_len);
Isigma_truncated = Isigma_truncated(1:min_len);
tau_lib = tau_lib(1:min_len);
tau_lsfit = tau_lsfit(1:min_len);
tau_truncated = tau_truncated(1:min_len);

% =========================================================================
% DOWNSAMPLE FOR VISUALIZATION (Speed up MATLAB)
% =========================================================================
% Skip every 100 points
skip_idx = 1:100:length(tspan_y_new); 

t_min_raw = min(tspan_y_new);
t_max_raw = max(tspan_y_new);

% Determine Mode
use_date_ticks = (t_max_raw - t_min_raw) < 10;
J2000_epoch    = datetime(2000, 1, 1, 12, 0, 0);

% Initialize manual ticks as empty
manual_xticks = [];

if use_date_ticks
    % --- DATE MODE ---
    tspan_plot = J2000_epoch + years(tspan_y_new);
    xlim_vals = [min(tspan_plot), max(tspan_plot)];
    t_str = '$t$';
else
    % --- YEAR MODE ---
    tspan_plot = tspan_y_new;
    t_str = '$t$ (years)';
    
    % Round to nearest integer FIRST to handle 200.1 -> 200
    % Then apply floor/ceil to ensure multiples of 10
    x_lim_min = floor(round(t_min_raw) / 10) * 10;
    x_lim_max = ceil(round(t_max_raw) / 10) * 10;
    xlim_vals = [x_lim_min, x_lim_max];
    
    % Calculate Ticks (Force start and end)
    range_val = x_lim_max - x_lim_min;
    rough_step = range_val / 5; 
    mag = 10^floor(log10(rough_step));
    norm = rough_step / mag;
    
    if norm < 1.5, step = 1*mag;
    elseif norm < 3.5, step = 2*mag;
    else, step = 5*mag;
    end
    
    manual_xticks = x_lim_min : step : x_lim_max;
    % Safety: ensure last tick is exactly x_lim_max
    if manual_xticks(end) ~= x_lim_max
        manual_xticks = [manual_xticks, x_lim_max];
    end
end

% Append "_fits" to filename to distinguish from the main plot
filename_lib_tile_fits = [filename_lib_tile, '_fits'];

% =========================================================================
% RMS CALCULATIONS & CONSOLE OUTPUT
% =========================================================================
% Calculate RMS for full fits
rms_rho_fit    = sqrt(mean((rho_lib - rho_lsfit).^2));
rms_Isigma_fit = sqrt(mean((Isigma_lib - Isigma_lsfit).^2));
rms_tau_fit    = sqrt(mean((tau_lib - tau_lsfit).^2));

% Calculate RMS for truncated fits
rms_rho_tr    = sqrt(mean((rho_lib - rho_truncated).^2));
rms_Isigma_tr = sqrt(mean((Isigma_lib - Isigma_truncated).^2));
rms_tau_tr    = sqrt(mean((tau_lib - tau_truncated).^2));

% Print to console
fprintf('================ FIT RMS ERRORS (%s) ================\n', amp_unit);
fprintf('Rho          | Fit: %10.4e | Truncated: %10.4e\n', rms_rho_fit, rms_rho_tr);
fprintf('Iota*Sigma   | Fit: %10.4e | Truncated: %10.4e\n', rms_Isigma_fit, rms_Isigma_tr);
fprintf('Tau          | Fit: %10.4e | Truncated: %10.4e\n', rms_tau_fit, rms_tau_tr);
fprintf('======================================================\n');

% =========================================================================
% FIGURE
% =========================================================================
fig_lib_tile_fits = figure;
tiledlayout(4, 1);

% =========================================================================
% TILE 1: Rho Fits
% =========================================================================
nexttile(1);
hold on;
title('Least square fit of the libration parameters');
ylabel(['$\rho$ (' amp_unit ')'], 'Interpreter', 'latex');

% Plot raw data first (solid black), then fits overlaid (dashed/dotted)
h_rho_raw = plot(tspan_plot(skip_idx), rho_lib(skip_idx),       '-k', 'LineWidth', lw_main, 'DisplayName', '$\rho$ computed');
h_rho_fit = plot(tspan_plot(skip_idx), rho_lsfit(skip_idx),     '--g', 'LineWidth', lw_main, 'DisplayName', sprintf('$\\rho$ fitted (RMS: %.2g)', rms_rho_fit));
h_rho_tr  = plot(tspan_plot(skip_idx), rho_truncated(skip_idx), ':r',  'LineWidth', lw_main+0.5, 'DisplayName', sprintf('$\\rho$ fit truncated (RMS: %.2g)', rms_rho_tr));

set_custom_yticks_td(rho_lib, rho_lsfit, rho_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_rho_raw, h_rho_fit, h_rho_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 2: Isigma Fits
% =========================================================================
nexttile(2);
hold on;
ylabel(['$\iota\sigma$ (' amp_unit ')'], 'Interpreter', 'latex');

h_sig_raw = plot(tspan_plot(skip_idx), Isigma_lib(skip_idx),       '-k', 'LineWidth', lw_main, 'DisplayName', '$\iota\sigma$ computed');
h_sig_fit = plot(tspan_plot(skip_idx), Isigma_lsfit(skip_idx),     '--g', 'LineWidth', lw_main, 'DisplayName', sprintf('$\\iota\\sigma$ fitted (RMS: %.2g)', rms_Isigma_fit));
h_sig_tr  = plot(tspan_plot(skip_idx), Isigma_truncated(skip_idx), ':r',  'LineWidth', lw_main+0.5, 'DisplayName', sprintf('$\\iota\\sigma$ fit truncated (RMS: %.2g)', rms_Isigma_tr));

set_custom_yticks_td(Isigma_lib, Isigma_lsfit, Isigma_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_sig_raw, h_sig_fit, h_sig_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 3: Tau Fits
% =========================================================================
nexttile(3);
hold on;
xlabel(t_str, 'Interpreter', 'latex');
ylabel(['$\tau$ (' amp_unit ')'], 'Interpreter', 'latex');

h_tau_raw = plot(tspan_plot(skip_idx), tau_lib(skip_idx),       '-k', 'LineWidth', lw_main, 'DisplayName', '$\tau$ computed');
h_tau_fit = plot(tspan_plot(skip_idx), tau_lsfit(skip_idx),     '--g', 'LineWidth', lw_main, 'DisplayName', sprintf('$\\tau$ fitted (RMS: %.2g)', rms_tau_fit));
h_tau_tr  = plot(tspan_plot(skip_idx), tau_truncated(skip_idx), ':r',  'LineWidth', lw_main+0.5, 'DisplayName', sprintf('$\\tau$ fit truncated (RMS: %.2g)', rms_tau_tr));

set_custom_yticks_td(tau_lib, tau_lsfit, tau_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_tau_raw, h_tau_fit, h_tau_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 4: Raw Data Spectrum
% =========================================================================
nexttile(4);
hold on; grid on;
xlabel('Frequency ($\mathrm{day}^{-1}$)', 'Interpreter', 'latex');
ylabel(['Amplitude (' amp_unit ')'], 'Interpreter', 'latex');

% Compute FFTs for RAW data
[AFP_rho, ~]    = fft_libration(rho_lib, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
[AFP_Isigma, ~] = fft_libration(Isigma_lib, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
[AFP_tau, ~]    = fft_libration(tau_lib, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);

h_tau_spec = loglog(AFP_tau(:,2)*day2tu, AFP_tau(:,1),       '-', 'LineWidth', lw_main, 'Color', colors(3,:));
h_sig_spec = loglog(AFP_Isigma(:,2)*day2tu, AFP_Isigma(:,1), '-', 'LineWidth', lw_main, 'Color', colors(2,:));
h_rho_spec = loglog(AFP_rho(:,2)*day2tu, AFP_rho(:,1),       '-', 'LineWidth', lw_main, 'Color', colors(1,:));

% Add free frequencies lines
free_freq_lines(sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d, colors, lw_main);

xlim_freq = [2*1e-5, 20];
ylim_freq = [1e-12, 1e-1];
xlim(xlim_freq);
ylim(ylim_freq);
set_custom_yticks_fd(xlim_freq, ylim_freq);

legend_lib_tile = legend([h_rho_spec, h_sig_spec, h_tau_spec], {sprintf('$\\rho$'), sprintf('$\\iota \\sigma$'), sprintf('$\\tau$')}, 'Interpreter', 'latex', 'Location', 'best');
set(legend_lib_tile, 'Box', 'off');

% Force renderer to OpenGL to prevent huge vectorized files
set(fig_lib_tile_fits, 'Renderer', 'opengl');

% Export Figure
export_AA_figure(fig_lib_tile_fits, filename_lib_tile_fits, wcm_half, hcm_half_2, fontsize, false);
end

% =========================================================================
% HELPER: Reduced Y-Ticks
% =========================================================================
function set_custom_yticks_td(varargin)
    % 1. Get Range
    global_min = inf; global_max = -inf; has_data = false;
    for k = 1:nargin
        v = varargin{k};
        if ~isempty(v)
            local_min = min(v, [], 'all'); local_max = max(v, [], 'all');
            if local_min < global_min, global_min = local_min; end
            if local_max > global_max, global_max = local_max; end
            has_data = true;
        end
    end
    if ~has_data, return; end
    
    if global_min == global_max
        if global_min==0, global_min=-1; global_max=1; 
        else, global_min=global_min*0.9; global_max=global_max*1.1; end
    end
    margin = (global_max - global_min) * 0.02; 
    ylim_min = global_min - margin;
    ylim_max = global_max + margin;
    
    % 2. Calculate Step (Dividing by 3 for fewer ticks)
    range_val = ylim_max - ylim_min;
    rough_step = range_val / 3; 
    
    mag = 10^floor(log10(rough_step));
    norm = rough_step / mag;
    if norm < 1.5, step = 1*mag;
    elseif norm < 3.5, step = 2*mag;
    else, step = 5*mag;
    end
    
    % 3. Apply
    y_ticks = (floor(ylim_min/step)*step) : step : (ceil(ylim_max/step)*step);
    
    ax = gca; grid off;
    ylim([ylim_min, ylim_max]);
    yticks(y_ticks);
    ytickangle(90);
    ax.YMinorTick = 'on';
    
    exponent_val = floor(log10(step));
    if exponent_val == 0
        ax.YAxis.ExponentMode = 'auto';
    else
        ax.YAxis.Exponent = exponent_val;
    end
end

%{
function fig_lib_tile_fits = plot_libration_fits( ...
    tspan_y_new, ...
    rho_lib, rho_lsfit, rho_truncated, ...
    Isigma_lib, Isigma_lsfit, Isigma_truncated, ...
    tau_lib, tau_lsfit, tau_truncated, ...
    dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff, ...
    amp_unit, time_unit, colors, lw_main, ...
    filename_lib_tile, wcm_half, hcm_half_2, fontsize, ...
    sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d)

% -------------------------
% 1. SETUP & INTELLIGENT LIMITS
% -------------------------
day2tu = 24 * 3600 / time_unit;

% =========================================================================
% DOWNSAMPLE FOR VISUALIZATION (Speed up MATLAB)
% =========================================================================
% Skip every 24 points (1 point per day instead of 1 per hour)
% Adjust this number higher (e.g., 100) if it is still too slow
skip_idx = 1:100:length(tspan_y_new); 

t_min_raw = min(tspan_y_new);
t_max_raw = max(tspan_y_new);

% Determine Mode
use_date_ticks = (t_max_raw - t_min_raw) < 10;
J2000_epoch    = datetime(2000, 1, 1, 12, 0, 0);

% Initialize manual ticks as empty
manual_xticks = [];

if use_date_ticks
    % --- DATE MODE ---
    tspan_plot = J2000_epoch + years(tspan_y_new);
    xlim_vals = [min(tspan_plot), max(tspan_plot)];
    t_str = '$t$';
else
    % --- YEAR MODE ---
    tspan_plot = tspan_y_new;
    t_str = '$t$ (years)';
    
    % Round to nearest integer FIRST to handle 200.1 -> 200
    % Then apply floor/ceil to ensure multiples of 10
    x_lim_min = floor(round(t_min_raw) / 10) * 10;
    x_lim_max = ceil(round(t_max_raw) / 10) * 10;
    xlim_vals = [x_lim_min, x_lim_max];
    
    % Calculate Ticks (Force start and end)
    range_val = x_lim_max - x_lim_min;
    rough_step = range_val / 5; 
    mag = 10^floor(log10(rough_step));
    norm = rough_step / mag;
    
    if norm < 1.5, step = 1*mag;
    elseif norm < 3.5, step = 2*mag;
    else, step = 5*mag;
    end
    
    manual_xticks = x_lim_min : step : x_lim_max;
    % Safety: ensure last tick is exactly x_lim_max
    if manual_xticks(end) ~= x_lim_max
        manual_xticks = [manual_xticks, x_lim_max];
    end
end

% Append "_fits" to filename to distinguish from the main plot
filename_lib_tile_fits = [filename_lib_tile, '_fits'];

% =========================================================================
% RMS CALCULATIONS & CONSOLE OUTPUT
% =========================================================================
% Calculate RMS for full fits
rms_rho_fit    = sqrt(mean((rho_lib - rho_lsfit).^2));
rms_Isigma_fit = sqrt(mean((Isigma_lib - Isigma_lsfit).^2));
rms_tau_fit    = sqrt(mean((tau_lib - tau_lsfit).^2));

% Calculate RMS for truncated fits
rms_rho_tr    = sqrt(mean((rho_lib - rho_truncated).^2));
rms_Isigma_tr = sqrt(mean((Isigma_lib - Isigma_truncated).^2));
rms_tau_tr    = sqrt(mean((tau_lib - tau_truncated).^2));

% Print to console
fprintf('================ FIT RMS ERRORS (%s) ================\n', amp_unit);
fprintf('Rho          | Fit: %10.4e | Truncated: %10.4e\n', rms_rho_fit, rms_rho_tr);
fprintf('Iota*Sigma   | Fit: %10.4e | Truncated: %10.4e\n', rms_Isigma_fit, rms_Isigma_tr);
fprintf('Tau          | Fit: %10.4e | Truncated: %10.4e\n', rms_tau_fit, rms_tau_tr);
fprintf('======================================================\n');

% =========================================================================
% FIGURE
% =========================================================================
fig_lib_tile_fits = figure;
tiledlayout(4, 1);

% =========================================================================
% TILE 1: Rho Fits
% =========================================================================
nexttile(1);
hold on;
title('Least square fit of the libration parameters');
ylabel(['$\rho$ (' amp_unit ')'], 'Interpreter', 'latex');

% Plot raw data first (solid black), then fits overlaid (dashed/dotted)
h_rho_raw = plot(tspan_plot(skip_idx), rho_lib(skip_idx),       '-k', 'LineWidth', lw_main, 'DisplayName', '$\rho$ computed');
h_rho_fit = plot(tspan_plot(skip_idx), rho_lsfit(skip_idx),     '--g', 'LineWidth', lw_main, 'DisplayName', sprintf('$\\rho$ fitted (RMS: %.2g)', rms_rho_fit));
h_rho_tr  = plot(tspan_plot(skip_idx), rho_truncated(skip_idx), ':r',  'LineWidth', lw_main+0.5, 'DisplayName', sprintf('$\\rho$ fit truncated (RMS: %.2g)', rms_rho_tr));

set_custom_yticks_td(rho_lib, rho_lsfit, rho_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_rho_raw, h_rho_fit, h_rho_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 2: Isigma Fits
% =========================================================================
nexttile(2);
hold on;
ylabel(['$\iota\sigma$ (' amp_unit ')'], 'Interpreter', 'latex');

h_sig_raw = plot(tspan_plot(skip_idx), Isigma_lib(skip_idx),       '-k', 'LineWidth', lw_main, 'DisplayName', '$\iota\sigma$ computed');
h_sig_fit = plot(tspan_plot(skip_idx), Isigma_lsfit(skip_idx),     '--g', 'LineWidth', lw_main, 'DisplayName', sprintf('$\\iota\\sigma$ fitted (RMS: %.2g)', rms_Isigma_fit));
h_sig_tr  = plot(tspan_plot(skip_idx), Isigma_truncated(skip_idx), ':r',  'LineWidth', lw_main+0.5, 'DisplayName', sprintf('$\\iota\\sigma$ fit truncated (RMS: %.2g)', rms_Isigma_tr));

set_custom_yticks_td(Isigma_lib, Isigma_lsfit, Isigma_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_sig_raw, h_sig_fit, h_sig_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 3: Tau Fits
% =========================================================================
nexttile(3);
hold on;
xlabel(t_str, 'Interpreter', 'latex');
ylabel(['$\tau$ (' amp_unit ')'], 'Interpreter', 'latex');

h_tau_raw = plot(tspan_plot(skip_idx), tau_lib(skip_idx),       '-k', 'LineWidth', lw_main, 'DisplayName', '$\tau$ computed');
h_tau_fit = plot(tspan_plot(skip_idx), tau_lsfit(skip_idx),     '--g', 'LineWidth', lw_main, 'DisplayName', sprintf('$\\tau$ fitted (RMS: %.2g)', rms_tau_fit));
h_tau_tr  = plot(tspan_plot(skip_idx), tau_truncated(skip_idx), ':r',  'LineWidth', lw_main+0.5, 'DisplayName', sprintf('$\\tau$ fit truncated (RMS: %.2g)', rms_tau_tr));

set_custom_yticks_td(tau_lib, tau_lsfit, tau_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_tau_raw, h_tau_fit, h_tau_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 4: Raw Data Spectrum
% =========================================================================
nexttile(4);
hold on; grid on;
xlabel('Frequency ($\mathrm{day}^{-1}$)', 'Interpreter', 'latex');
ylabel(['Amplitude (' amp_unit ')'], 'Interpreter', 'latex');

% Compute FFTs for RAW data
[AFP_rho, ~]    = fft_libration(rho_lib, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
[AFP_Isigma, ~] = fft_libration(Isigma_lib, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
[AFP_tau, ~]    = fft_libration(tau_lib, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);

h_tau_spec = loglog(AFP_tau(:,2)*day2tu, AFP_tau(:,1),       '-', 'LineWidth', lw_main, 'Color', colors(3,:));
h_sig_spec = loglog(AFP_Isigma(:,2)*day2tu, AFP_Isigma(:,1), '-', 'LineWidth', lw_main, 'Color', colors(2,:));
h_rho_spec = loglog(AFP_rho(:,2)*day2tu, AFP_rho(:,1),       '-', 'LineWidth', lw_main, 'Color', colors(1,:));

% Add free frequencies lines
free_freq_lines(sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d, colors, lw_main);

xlim_freq = [2*1e-5, 20];
ylim_freq = [1e-12, 1e-1];
xlim(xlim_freq);
ylim(ylim_freq);
set_custom_yticks_fd(xlim_freq, ylim_freq);

legend_lib_tile = legend([h_rho_spec, h_sig_spec, h_tau_spec], {sprintf('$\\rho$'), sprintf('$\\iota \\sigma$'), sprintf('$\\tau$')}, 'Interpreter', 'latex', 'Location', 'best');
set(legend_lib_tile, 'Box', 'off');

% Export Figure
export_AA_figure(fig_lib_tile_fits, filename_lib_tile_fits, wcm_half, hcm_half_2, fontsize, false);
end

% =========================================================================
% HELPER: Reduced Y-Ticks
% =========================================================================
function set_custom_yticks_td(varargin)
    % 1. Get Range
    global_min = inf; global_max = -inf; has_data = false;
    for k = 1:nargin
        v = varargin{k};
        if ~isempty(v)
            local_min = min(v, [], 'all'); local_max = max(v, [], 'all');
            if local_min < global_min, global_min = local_min; end
            if local_max > global_max, global_max = local_max; end
            has_data = true;
        end
    end
    if ~has_data, return; end
    
    if global_min == global_max
        if global_min==0, global_min=-1; global_max=1; 
        else, global_min=global_min*0.9; global_max=global_max*1.1; end
    end
    margin = (global_max - global_min) * 0.02; 
    ylim_min = global_min - margin;
    ylim_max = global_max + margin;
    
    % 2. Calculate Step (Dividing by 3 for fewer ticks)
    range_val = ylim_max - ylim_min;
    rough_step = range_val / 3; 
    
    mag = 10^floor(log10(rough_step));
    norm = rough_step / mag;
    if norm < 1.5, step = 1*mag;
    elseif norm < 3.5, step = 2*mag;
    else, step = 5*mag;
    end
    
    % 3. Apply
    y_ticks = (floor(ylim_min/step)*step) : step : (ceil(ylim_max/step)*step);
    
    ax = gca; grid off;
    ylim([ylim_min, ylim_max]);
    yticks(y_ticks);
    ytickangle(90);
    ax.YMinorTick = 'on';
    
    exponent_val = floor(log10(step));
    if exponent_val == 0
        ax.YAxis.ExponentMode = 'auto';
    else
        ax.YAxis.Exponent = exponent_val;
    end
end
%{
function fig_lib_tile_fits = plot_libration_fits( ...
    tspan_y_new, ...
    rho_lib, rho_lsfit, rho_truncated, ...
    Isigma_lib, Isigma_lsfit, Isigma_truncated, ...
    tau_lib, tau_lsfit, tau_truncated, ...
    dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff, ...
    amp_unit, time_unit, colors, lw_main, ...
    filename_lib_tile, wcm_half, hcm_half_2, fontsize, ...
    sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d)

% -------------------------
% 1. SETUP & INTELLIGENT LIMITS
% -------------------------
day2tu = 24 * 3600 / time_unit;

% =========================================================================
% DOWNSAMPLE FOR VISUALIZATION (Speed up MATLAB)
% =========================================================================
% Skip every 24 points (1 point per day instead of 1 per hour)
% Adjust this number higher (e.g., 100) if it is still too slow
skip_idx = 1:100:length(tspan_y_new); 



t_min_raw = min(tspan_y_new);
t_max_raw = max(tspan_y_new);

% Determine Mode
use_date_ticks = (t_max_raw - t_min_raw) < 10;
J2000_epoch    = datetime(2000, 1, 1, 12, 0, 0);

% Initialize manual ticks as empty
manual_xticks = [];

if use_date_ticks
    % --- DATE MODE ---
    tspan_plot = J2000_epoch + years(tspan_y_new);
    xlim_vals = [min(tspan_plot), max(tspan_plot)];
    t_str = '$t$';
else
    % --- YEAR MODE ---
    tspan_plot = tspan_y_new;
    t_str = '$t$ (years)';
    
    % Round to nearest integer FIRST to handle 200.1 -> 200
    % Then apply floor/ceil to ensure multiples of 10
    x_lim_min = floor(round(t_min_raw) / 10) * 10;
    x_lim_max = ceil(round(t_max_raw) / 10) * 10;
    xlim_vals = [x_lim_min, x_lim_max];
    
    % Calculate Ticks (Force start and end)
    range_val = x_lim_max - x_lim_min;
    rough_step = range_val / 5; 
    mag = 10^floor(log10(rough_step));
    norm = rough_step / mag;
    
    if norm < 1.5, step = 1*mag;
    elseif norm < 3.5, step = 2*mag;
    else, step = 5*mag;
    end
    
    manual_xticks = x_lim_min : step : x_lim_max;
    % Safety: ensure last tick is exactly x_lim_max
    if manual_xticks(end) ~= x_lim_max
        manual_xticks = [manual_xticks, x_lim_max];
    end
end

% Append "_fits" to filename to distinguish from the main plot
filename_lib_tile_fits = [filename_lib_tile, '_fits'];

% =========================================================================
% FIGURE
% =========================================================================
fig_lib_tile_fits = figure;
tiledlayout(4, 1);

% =========================================================================
% TILE 1: Rho Fits
% =========================================================================
nexttile(1);
hold on;
title('Least square fit of the libration parameters');
ylabel(['$\rho$ (' amp_unit ')'], 'Interpreter', 'latex');


% Plot raw data first (solid black), then fits overlaid (dashed/dotted)
h_rho_raw = plot(tspan_plot(skip_idx), rho_lib(skip_idx),       '-k', 'LineWidth', lw_main, 'DisplayName', '$\rho$ computed');
h_rho_fit = plot(tspan_plot(skip_idx), rho_lsfit(skip_idx),     '--g', 'LineWidth', lw_main, 'DisplayName', '$\rho$ fitted');
h_rho_tr  = plot(tspan_plot(skip_idx), rho_truncated(skip_idx), ':r',  'LineWidth', lw_main+0.5, 'DisplayName', '$\rho$ fit truncated');

set_custom_yticks_td(rho_lib, rho_lsfit, rho_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_rho_raw, h_rho_fit, h_rho_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 2: Isigma Fits
% =========================================================================
nexttile(2);
hold on;
ylabel(['$\iota\sigma$ (' amp_unit ')'], 'Interpreter', 'latex');

h_sig_raw = plot(tspan_plot(skip_idx), Isigma_lib(skip_idx),       '-k', 'LineWidth', lw_main, 'DisplayName', '$\iota\sigma$ computed');
h_sig_fit = plot(tspan_plot(skip_idx), Isigma_lsfit(skip_idx),     '--g', 'LineWidth', lw_main, 'DisplayName', '$\iota\sigma$ fitted');
h_sig_tr  = plot(tspan_plot(skip_idx), Isigma_truncated(skip_idx), ':r',  'LineWidth', lw_main+0.5, 'DisplayName', '$\iota\sigma$ fit truncated');

set_custom_yticks_td(Isigma_lib, Isigma_lsfit, Isigma_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_sig_raw, h_sig_fit, h_sig_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 3: Tau Fits
% =========================================================================
nexttile(3);
hold on;
xlabel(t_str, 'Interpreter', 'latex');
ylabel(['$\tau$ (' amp_unit ')'], 'Interpreter', 'latex');

h_tau_raw = plot(tspan_plot(skip_idx), tau_lib(skip_idx),       '-k', 'LineWidth', lw_main, 'DisplayName', '$\tau$ computed');
h_tau_fit = plot(tspan_plot(skip_idx), tau_lsfit(skip_idx),     '--g', 'LineWidth', lw_main, 'DisplayName', '$\tau$ fitted');
h_tau_tr  = plot(tspan_plot(skip_idx), tau_truncated(skip_idx), ':r',  'LineWidth', lw_main+0.5, 'DisplayName', '$\tau$ fit truncated');

set_custom_yticks_td(tau_lib, tau_lsfit, tau_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_tau_raw, h_tau_fit, h_tau_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 4: Raw Data Spectrum
% =========================================================================
nexttile(4);
hold on; grid on;
xlabel('Frequency ($\mathrm{day}^{-1}$)', 'Interpreter', 'latex');
ylabel(['Amplitude (' amp_unit ')'], 'Interpreter', 'latex');

% Compute FFTs for RAW data
[AFP_rho, ~]    = fft_libration(rho_lib, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
[AFP_Isigma, ~] = fft_libration(Isigma_lib, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
[AFP_tau, ~]    = fft_libration(tau_lib, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);

h_tau_spec = loglog(AFP_tau(:,2)*day2tu, AFP_tau(:,1),       '-', 'LineWidth', lw_main, 'Color', colors(3,:));
h_sig_spec = loglog(AFP_Isigma(:,2)*day2tu, AFP_Isigma(:,1), '-', 'LineWidth', lw_main, 'Color', colors(2,:));
h_rho_spec = loglog(AFP_rho(:,2)*day2tu, AFP_rho(:,1),       '-', 'LineWidth', lw_main, 'Color', colors(1,:));

% Add free frequencies lines
free_freq_lines(sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d, colors, lw_main);

xlim_freq = [2*1e-5, 20];
ylim_freq = [1e-12, 1e-1];
xlim(xlim_freq);
ylim(ylim_freq);
set_custom_yticks_fd(xlim_freq, ylim_freq);

legend_lib_tile = legend([h_rho_spec, h_sig_spec, h_tau_spec], {sprintf('$\\rho$'), sprintf('$\\iota \\sigma$'), sprintf('$\\tau$')}, 'Interpreter', 'latex', 'Location', 'best');
set(legend_lib_tile, 'Box', 'off');

% Export Figure
export_AA_figure(fig_lib_tile_fits, filename_lib_tile_fits, wcm_half, hcm_half_2, fontsize, false);
end

% =========================================================================
% HELPER: Reduced Y-Ticks
% =========================================================================
function set_custom_yticks_td(varargin)
    % 1. Get Range
    global_min = inf; global_max = -inf; has_data = false;
    for k = 1:nargin
        v = varargin{k};
        if ~isempty(v)
            local_min = min(v, [], 'all'); local_max = max(v, [], 'all');
            if local_min < global_min, global_min = local_min; end
            if local_max > global_max, global_max = local_max; end
            has_data = true;
        end
    end
    if ~has_data, return; end
    
    if global_min == global_max
        if global_min==0, global_min=-1; global_max=1; 
        else, global_min=global_min*0.9; global_max=global_max*1.1; end
    end
    margin = (global_max - global_min) * 0.02; 
    ylim_min = global_min - margin;
    ylim_max = global_max + margin;
    
    % 2. Calculate Step (Dividing by 3 for fewer ticks)
    range_val = ylim_max - ylim_min;
    rough_step = range_val / 3; 
    
    mag = 10^floor(log10(rough_step));
    norm = rough_step / mag;
    if norm < 1.5, step = 1*mag;
    elseif norm < 3.5, step = 2*mag;
    else, step = 5*mag;
    end
    
    % 3. Apply
    y_ticks = (floor(ylim_min/step)*step) : step : (ceil(ylim_max/step)*step);
    
    ax = gca; grid off;
    ylim([ylim_min, ylim_max]);
    yticks(y_ticks);
    ytickangle(90);
    ax.YMinorTick = 'on';
    
    exponent_val = floor(log10(step));
    if exponent_val == 0
        ax.YAxis.ExponentMode = 'auto';
    else
        ax.YAxis.Exponent = exponent_val;
    end
end
%}

%}