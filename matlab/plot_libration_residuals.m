function fig_lib_tile_res = plot_libration_residuals( ...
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

% -------------------------
% Continue Setup
% -------------------------
t_min_raw = min(tspan_y_new);
t_max_raw = max(tspan_y_new);

% =========================================================================
% DOWNSAMPLE FOR VISUALIZATION (Speed up MATLAB)
% =========================================================================
% Skip every 100 points
skip_idx = 1:100:length(tspan_y_new); 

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

% Append "_res" to filename to distinguish from the main plot
filename_lib_tile_res = [filename_lib_tile, '_res'];

% =========================================================================
% FIGURE
% =========================================================================
fig_lib_tile_res = figure;
tiledlayout(4, 1);

% =========================================================================
% TILE 1: Rho Residuals
% =========================================================================
nexttile(1);
hold on;
title('Least square fit residuals of the libration parameters');
ylabel(['$\rho$ (' amp_unit ')'], 'Interpreter', 'latex');


h_rho    = plot(tspan_plot(skip_idx), rho_lib(skip_idx) - rho_lsfit(skip_idx),     'LineWidth', lw_main, 'Color', 'g', 'DisplayName', sprintf('$\\rho$ computed $-$ fitted'));
h_rho_tr = plot(tspan_plot(skip_idx), rho_lib(skip_idx) - rho_truncated(skip_idx), 'LineWidth', lw_main, 'Color', 'r', 'DisplayName', sprintf('$\\rho$ computed $-$ fit truncated'));

set_custom_yticks_td(rho_lib - rho_lsfit, rho_lib - rho_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_rho, h_rho_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 2: Isigma Residuals
% =========================================================================
nexttile(2);
hold on;
ylabel(['$\iota\sigma$ (' amp_unit ')'], 'Interpreter', 'latex');

h_sig    = plot(tspan_plot(skip_idx), Isigma_lib(skip_idx) - Isigma_lsfit(skip_idx),     '-', 'LineWidth', lw_main, 'Color', 'g', 'DisplayName', sprintf('$\\iota \\sigma$ computed $-$ fitted'));
h_sig_tr = plot(tspan_plot(skip_idx), Isigma_lib(skip_idx) - Isigma_truncated(skip_idx), '-', 'LineWidth', lw_main, 'Color', 'r', 'DisplayName', sprintf('$\\iota \\sigma$ computed $-$ fit truncated'));

set_custom_yticks_td(Isigma_lib - Isigma_lsfit, Isigma_lib - Isigma_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_sig, h_sig_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 3: Tau Residuals
% =========================================================================
nexttile(3);
hold on;
xlabel(t_str, 'Interpreter', 'latex');
ylabel(['$\tau$ (' amp_unit ')'], 'Interpreter', 'latex');

h_tau    = plot(tspan_plot(skip_idx), tau_lib(skip_idx) - tau_lsfit(skip_idx),     '-', 'LineWidth', lw_main, 'Color', 'g', 'DisplayName', sprintf('$\\tau$ computed $-$ fitted'));
h_tau_tr = plot(tspan_plot(skip_idx), tau_lib(skip_idx) - tau_truncated(skip_idx), '-', 'LineWidth', lw_main, 'Color', 'r', 'DisplayName', sprintf('$\\tau$ computed $-$ fit truncated'));

set_custom_yticks_td(tau_lib - tau_lsfit, tau_lib - tau_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_tau, h_tau_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% =========================================================================
% TILE 4: Residuals Spectrum
% =========================================================================
nexttile(4);
hold on; grid on;
xlabel('Frequency ($\mathrm{day}^{-1}$)', 'Interpreter', 'latex');
ylabel(['Amplitude (' amp_unit ')'], 'Interpreter', 'latex');

% Compute FFTs for residuals
[AFP_rho_res, ~]    = fft_libration(rho_lib - rho_lsfit, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
[AFP_Isigma_res, ~] = fft_libration(Isigma_lib - Isigma_lsfit, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
[AFP_tau_res, ~]    = fft_libration(tau_lib - tau_lsfit, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);

h_tau = loglog(AFP_tau_res(:,2)*day2tu, AFP_tau_res(:,1),       '-', 'LineWidth', lw_main, 'Color', colors(3,:));
h_sig = loglog(AFP_Isigma_res(:,2)*day2tu, AFP_Isigma_res(:,1), '-', 'LineWidth', lw_main, 'Color', colors(2,:));
h_rho = loglog(AFP_rho_res(:,2)*day2tu, AFP_rho_res(:,1),       '-', 'LineWidth', lw_main, 'Color', colors(1,:));

% Add free frequencies lines
free_freq_lines(sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d, colors, lw_main);

xlim_freq = [2*1e-5, 20];
ylim_freq = [1e-12, 1e-1];
xlim(xlim_freq);
ylim(ylim_freq);
set_custom_yticks_fd(xlim_freq, ylim_freq);

legend_lib_tile = legend([h_rho, h_sig, h_tau], {sprintf('$\\rho$'), sprintf('$\\iota \\sigma$'), sprintf('$\\tau$')}, 'Interpreter', 'latex', 'Location', 'best');
set(legend_lib_tile, 'Box', 'off');

% Force renderer to OpenGL to resolve "Vectorized content" warning
set(fig_lib_tile_res, 'Renderer', 'opengl');

% Export Figure
export_AA_figure(fig_lib_tile_res, filename_lib_tile_res, wcm_half, hcm_half_2, fontsize, false);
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
function fig_lib_tile_res = plot_libration_residuals( ...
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

t_min_raw = min(tspan_y_new);
t_max_raw = max(tspan_y_new);

% =========================================================================
% DOWNSAMPLE FOR VISUALIZATION (Speed up MATLAB)
% =========================================================================
% Skip every 24 points (1 point per day instead of 1 per hour)
% Adjust this number higher (e.g., 100) if it is still too slow
skip_idx = 1:100:length(tspan_y_new); 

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

% Append "_res" to filename to distinguish from the main plot
filename_lib_tile_res = [filename_lib_tile, '_res'];

% =========================================================================
% FIGURE
% =========================================================================
fig_lib_tile_res = figure;
tiledlayout(4, 1);

% =========================================================================
% TILE 1: Rho Residuals
% =========================================================================
nexttile(1);
hold on;
title('Least square fit residuals of the libration parameters');
ylabel(['$\rho$ (' amp_unit ')'], 'Interpreter', 'latex');


h_rho    = plot(tspan_plot(skip_idx), rho_lib(skip_idx) - rho_lsfit(skip_idx),     'LineWidth', lw_main, 'Color', 'g', 'DisplayName', sprintf('$\\rho$ computed $-$ fitted'));
h_rho_tr = plot(tspan_plot(skip_idx), rho_lib(skip_idx) - rho_truncated(skip_idx), 'LineWidth', lw_main, 'Color', 'r', 'DisplayName', sprintf('$\\rho$ computed $-$ fit truncated'));

set_custom_yticks_td(rho_lib - rho_lsfit, rho_lib - rho_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_rho, h_rho_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');

% 
% legend_lib_tile1 = legend(h_rho, {sprintf('$\\rho$ computed $-$ fitted')}, 'Interpreter', 'latex', 'Location', 'northeast');
% set(legend_lib_tile1, 'Box', 'off');

% =========================================================================
% TILE 2: Isigma Residuals
% =========================================================================
nexttile(2);
hold on;
ylabel(['$\iota\sigma$ (' amp_unit ')'], 'Interpreter', 'latex');

h_sig    = plot(tspan_plot(skip_idx), Isigma_lib(skip_idx) - Isigma_lsfit(skip_idx),     '-', 'LineWidth', lw_main, 'Color', 'g', 'DisplayName', sprintf('$\\iota \\sigma$ computed $-$ fitted'));
h_sig_tr = plot(tspan_plot(skip_idx), Isigma_lib(skip_idx) - Isigma_truncated(skip_idx), '-', 'LineWidth', lw_main, 'Color', 'r', 'DisplayName', sprintf('$\\iota \\sigma$ computed $-$ fit truncated'));

set_custom_yticks_td(Isigma_lib - Isigma_lsfit, Isigma_lib - Isigma_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_sig, h_sig_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');
% legend_lib_tile2 = legend(h_sig, {sprintf('$\\iota \\sigma$ computed $-$ fitted')}, 'Interpreter', 'latex', 'Location', 'northeast');
% set(legend_lib_tile2, 'Box', 'off');

% =========================================================================
% TILE 3: Tau Residuals
% =========================================================================
nexttile(3);
hold on;
xlabel(t_str, 'Interpreter', 'latex');
ylabel(['$\tau$ (' amp_unit ')'], 'Interpreter', 'latex');

h_tau    = plot(tspan_plot(skip_idx), tau_lib(skip_idx) - tau_lsfit(skip_idx),     '-', 'LineWidth', lw_main, 'Color', 'g', 'DisplayName', sprintf('$\\tau$ computed $-$ fitted'));
h_tau_tr = plot(tspan_plot(skip_idx), tau_lib(skip_idx) - tau_truncated(skip_idx), '-', 'LineWidth', lw_main, 'Color', 'r', 'DisplayName', sprintf('$\\tau$ computed $-$ fit truncated'));

set_custom_yticks_td(tau_lib - tau_lsfit, tau_lib - tau_truncated);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end

legend([h_tau, h_tau_tr], 'Interpreter', 'latex', 'Location', 'best', 'Box', 'off');
% 
% legend_lib_tile3 = legend(h_tau_fit, {sprintf('$\\tau$ computed $-$ fitted')}, 'Interpreter', 'latex', 'Location', 'northeast');
% set(legend_lib_tile3, 'Box', 'off');

% =========================================================================
% TILE 4: Residuals Spectrum
% =========================================================================
nexttile(4);
hold on; grid on;
xlabel('Frequency ($\mathrm{day}^{-1}$)', 'Interpreter', 'latex');
ylabel(['Amplitude (' amp_unit ')'], 'Interpreter', 'latex');

% Compute FFTs for residuals
[AFP_rho_res, ~]    = fft_libration(rho_lib - rho_lsfit, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
[AFP_Isigma_res, ~] = fft_libration(Isigma_lib - Isigma_lsfit, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
[AFP_tau_res, ~]    = fft_libration(tau_lib - tau_lsfit, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);

h_tau = loglog(AFP_tau_res(:,2)*day2tu, AFP_tau_res(:,1),       '-', 'LineWidth', lw_main, 'Color', colors(3,:));
h_sig = loglog(AFP_Isigma_res(:,2)*day2tu, AFP_Isigma_res(:,1), '-', 'LineWidth', lw_main, 'Color', colors(2,:));
h_rho = loglog(AFP_rho_res(:,2)*day2tu, AFP_rho_res(:,1),       '-', 'LineWidth', lw_main, 'Color', colors(1,:));

% Add free frequencies lines
free_freq_lines(sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d, colors, lw_main);

xlim_freq = [2*1e-5, 20];
ylim_freq = [1e-12, 1e-1];
xlim(xlim_freq);
ylim(ylim_freq);
set_custom_yticks_fd(xlim_freq, ylim_freq);

legend_lib_tile = legend([h_rho, h_sig, h_tau], {sprintf('$\\rho$'), sprintf('$\\iota \\sigma$'), sprintf('$\\tau$')}, 'Interpreter', 'latex', 'Location', 'best');
set(legend_lib_tile, 'Box', 'off');

% Export Figure
export_AA_figure(fig_lib_tile_res, filename_lib_tile_res, wcm_half, hcm_half_2, fontsize, false);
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