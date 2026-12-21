function fig_lib_tile = plot_libration_angles( ...
    tspan_y_new, epsilon_new, incl_eph_Laplace, ...
    theta_prime, Isigma_lib, tau_lib, ...
    theta_prime_bad, Isigma_lib_bad, tau_lib_bad, ...
    AFP_rho, AFP_Isigma, AFP_tau, ...
    AFP_rho_bad, AFP_Isigma_bad, AFP_tau_bad, ...
    plot_bad, show_legend, filename_lib_tile, ...
    amp_unit, time_unit, satellite_str, ...
    colors, faint_colors, lw_thin, plot_lib_spectrum, ...
    wcm_half, hcm_half_2, fontsize, export_flag, ...
    sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d, ...
    varargin)

% -------------------------
% 1. SETUP & INTELLIGENT LIMITS
% -------------------------
compute_lsfit = false;
day2tu = 24 * 3600 / time_unit;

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
    
    % FIX: Round to nearest integer FIRST to handle 200.1 -> 200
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

% -------------------------
% Filename Generation
% -------------------------
if t_min_raw < 1500, base_year = 2000; else, base_year = 0; end
d_start = datetime(base_year + floor(t_min_raw), 1, 1) + days((t_min_raw - floor(t_min_raw)) * 365.25);
d_end   = datetime(base_year + floor(t_max_raw), 1, 1) + days((t_max_raw - floor(t_max_raw)) * 365.25);
date_suffix = sprintf('_%s_%s', upper(string(d_start, 'MMMyyyy')), upper(string(d_end, 'MMMyyyy')));
filename_lib_tile = [filename_lib_tile, date_suffix];

% -------------------------
% Optional Args
% -------------------------
if ~isempty(varargin), compute_lsfit = varargin{1}; end
if compute_lsfit
    iota = varargin{2}; rho_lsfit = varargin{3}; rho_truncated = varargin{4};
    Isigma_lsfit = varargin{5}; Isigma_truncated = varargin{6};
    tau_lsfit = varargin{7}; tau_truncated = varargin{8};
end
legend_cell_lib = {sprintf('$\\rho$'), sprintf('$\\iota \\sigma$'), sprintf('$\\tau$')};

% =========================================================================
% SAFETY: ALIGN ARRAY LENGTHS TO PREVENT DIMENSION ERRORS
% =========================================================================
% Find the absolute minimum length among the main time-domain arrays
min_len = min([length(tspan_plot), length(epsilon_new), length(incl_eph_Laplace), ...
    length(theta_prime), length(Isigma_lib), length(tau_lib)]);

if plot_bad
    min_len = min([min_len, length(theta_prime_bad), length(Isigma_lib_bad), length(tau_lib_bad)]);
end

if compute_lsfit
    min_len = min([min_len, length(rho_lsfit), length(rho_truncated), ...
        length(Isigma_lsfit), length(Isigma_truncated), length(tau_lsfit), length(tau_truncated)]);
end

% Truncate everything to this exact minimum length
tspan_plot = tspan_plot(1:min_len);
epsilon_new = epsilon_new(1:min_len);
incl_eph_Laplace = incl_eph_Laplace(1:min_len);
theta_prime = theta_prime(1:min_len);
Isigma_lib = Isigma_lib(1:min_len);
tau_lib = tau_lib(1:min_len);

if plot_bad
    theta_prime_bad = theta_prime_bad(1:min_len);
    Isigma_lib_bad = Isigma_lib_bad(1:min_len);
    tau_lib_bad = tau_lib_bad(1:min_len);
end

if compute_lsfit
    if numel(iota) > 1, iota = iota(1:min_len); end % Only truncate if iota is an array
    rho_lsfit = rho_lsfit(1:min_len);
    rho_truncated = rho_truncated(1:min_len);
    Isigma_lsfit = Isigma_lsfit(1:min_len);
    Isigma_truncated = Isigma_truncated(1:min_len);
    tau_lsfit = tau_lsfit(1:min_len);
    tau_truncated = tau_truncated(1:min_len);
end

% =========================================================================
% FIGURE
% =========================================================================
fig_lib_tile = figure;
if plot_lib_spectrum, tiledlayout(4,1); else, tiledlayout(3,1); end

% =========================================================================
% TILE 1
% =========================================================================
nexttile(1); hold on
ylabel(['$\epsilon$, $i$, $\theta^\prime$ (' amp_unit ')'], 'Interpreter','latex');

if plot_bad
    plot(tspan_plot, theta_prime_bad, 'LineWidth', lw_thin, 'Color', faint_colors(2,:));
end
h_eps   = plot(tspan_plot, epsilon_new, 'LineWidth', lw_thin, 'Color', colors(4,:));
h_incl  = plot(tspan_plot, incl_eph_Laplace, 'LineWidth', lw_thin, 'Color', colors(5,:));
h_theta = plot(tspan_plot, theta_prime, 'LineWidth', lw_thin, 'Color', colors(2,:));

if compute_lsfit
    plot(tspan_plot, iota + rho_lsfit, 'LineWidth', lw_thin, 'Color','g');
    plot(tspan_plot, iota + rho_truncated, 'LineWidth', lw_thin, 'Color','r');
end

if show_legend || strcmp(satellite_str,'callisto')
    lg = legend([h_eps, h_incl, h_theta], {sprintf('$\\epsilon$'), sprintf('$i$'), sprintf('$\\theta^\\prime$')}, ...
        'Interpreter','latex','Location','northeast');
    set(lg,'Box','off');
end

set_custom_yticks_td(0, epsilon_new, incl_eph_Laplace, theta_prime);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end


% =========================================================================
% TILE 2
% =========================================================================
nexttile(2); hold on
ylabel(['$\iota\sigma$ (' amp_unit ')'], 'Interpreter','latex');

if plot_bad
    plot(tspan_plot, Isigma_lib_bad, '-', 'LineWidth', lw_thin, 'Color', faint_colors(1,:));
end
h_sig = plot(tspan_plot, Isigma_lib, '-', 'LineWidth', lw_thin, 'Color', colors(1,:));

if compute_lsfit
    plot(tspan_plot, Isigma_lsfit, 'LineWidth', lw_thin, 'Color','g');
    plot(tspan_plot, Isigma_truncated, 'LineWidth', lw_thin, 'Color','r');
end

if show_legend || strcmp(satellite_str,'callisto')
    lg = legend(h_sig, {sprintf('$\\iota \\sigma$')}, 'Interpreter','latex','Location','northeast');
    set(lg,'Box','off');
end

set_custom_yticks_td(Isigma_lib);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end


% =========================================================================
% TILE 3
% =========================================================================
nexttile(3); hold on
xlabel(t_str,'Interpreter','latex');
ylabel(['$\tau$ (' amp_unit ')'], 'Interpreter','latex');

if plot_bad
    plot(tspan_plot, tau_lib_bad, '-', 'LineWidth', lw_thin, 'Color', faint_colors(3,:));
end
h_tau = plot(tspan_plot, tau_lib, '-', 'LineWidth', lw_thin, 'Color', colors(3,:));

if compute_lsfit
    plot(tspan_plot, tau_lsfit, 'LineWidth', lw_thin, 'Color','g');
    plot(tspan_plot, tau_truncated, 'LineWidth', lw_thin, 'Color','r');
end

if show_legend || strcmp(satellite_str,'callisto')
    lg = legend(h_tau, {sprintf('$\\tau$')}, 'Interpreter','latex','Location','northeast');
    set(lg,'Box','off');
end

set_custom_yticks_td(tau_lib);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end


% =========================================================================
% TILE 4 (Spectrum)
% =========================================================================
if plot_lib_spectrum
    nexttile(4); hold on; grid on;
    xlabel('Frequency ($\mathrm{day}^{-1}$)', 'Interpreter', 'latex');
    ylabel(['Amplitude (' amp_unit ')'], 'Interpreter', 'latex');
    
    loglog(AFP_tau_bad(:,2)*day2tu, AFP_tau_bad(:,1),       '-', 'LineWidth', lw_thin, 'Color', faint_colors(3,:));
    loglog(AFP_Isigma_bad(:,2)*day2tu, AFP_Isigma_bad(:,1), '-', 'LineWidth', lw_thin, 'Color', faint_colors(2,:));
    loglog(AFP_rho_bad(:,2)*day2tu, AFP_rho_bad(:,1),       '-', 'LineWidth', lw_thin, 'Color', faint_colors(1,:));
    
    h_tau = loglog(AFP_tau(:,2)*day2tu, AFP_tau(:,1),       '-', 'LineWidth', lw_thin, 'Color', colors(3,:));
    h_sig = loglog(AFP_Isigma(:,2)*day2tu, AFP_Isigma(:,1), '-', 'LineWidth', lw_thin, 'Color', colors(2,:));
    h_rho = loglog(AFP_rho(:,2)*day2tu, AFP_rho(:,1),       '-', 'LineWidth', lw_thin, 'Color', colors(1,:));
    
    free_freq_lines(sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d, colors, lw_thin)
    
    xlim([2*1e-5, 20]);
    ylim([1e-12, 1e-1]);
    
    legend_lib_tile = legend([h_rho, h_sig, h_tau], legend_cell_lib, 'Interpreter', 'latex', 'Location', 'best');
    set(legend_lib_tile, 'Box', 'off');
end

% Force renderer to OpenGL to help rasterize massive datasets before export
set(fig_lib_tile, 'Renderer', 'opengl');

export_AA_figure(fig_lib_tile, filename_lib_tile, ...
    wcm_half, hcm_half_2, fontsize, export_flag);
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
function fig_lib_tile = plot_libration_angles( ...
    tspan_y_new, epsilon_new, incl_eph_Laplace, ...
    theta_prime, Isigma_lib, tau_lib, ...
    theta_prime_bad, Isigma_lib_bad, tau_lib_bad, ...
    AFP_rho, AFP_Isigma, AFP_tau, ...
    AFP_rho_bad, AFP_Isigma_bad, AFP_tau_bad, ...
    plot_bad, show_legend, filename_lib_tile, ...
    amp_unit, time_unit, satellite_str, ...
    colors, faint_colors, lw_thin, plot_lib_spectrum, ...
    wcm_half, hcm_half_2, fontsize, export_flag, ...
    sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d, ...
    varargin)

% -------------------------
% 1. SETUP & INTELLIGENT LIMITS
% -------------------------
compute_lsfit = false;
day2tu = 24 * 3600 / time_unit;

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
    
    % FIX: Round to nearest integer FIRST to handle 200.1 -> 200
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

% -------------------------
% Filename Generation
% -------------------------
if t_min_raw < 1500, base_year = 2000; else, base_year = 0; end
d_start = datetime(base_year + floor(t_min_raw), 1, 1) + days((t_min_raw - floor(t_min_raw)) * 365.25);
d_end   = datetime(base_year + floor(t_max_raw), 1, 1) + days((t_max_raw - floor(t_max_raw)) * 365.25);
date_suffix = sprintf('_%s_%s', upper(string(d_start, 'MMMyyyy')), upper(string(d_end, 'MMMyyyy')));
filename_lib_tile = [filename_lib_tile, date_suffix];

% -------------------------
% Optional Args
% -------------------------
if ~isempty(varargin), compute_lsfit = varargin{1}; end
if compute_lsfit
    iota = varargin{2}; rho_lsfit = varargin{3}; rho_truncated = varargin{4};
    Isigma_lsfit = varargin{5}; Isigma_truncated = varargin{6};
    tau_lsfit = varargin{7}; tau_truncated = varargin{8};
end
legend_cell_lib = {sprintf('$\\rho$'), sprintf('$\\iota \\sigma$'), sprintf('$\\tau$')};

% =========================================================================
% FIGURE
% =========================================================================
fig_lib_tile = figure;
if plot_lib_spectrum, tiledlayout(4,1); else, tiledlayout(3,1); end

% =========================================================================
% TILE 1
% =========================================================================
nexttile(1); hold on
ylabel(['$\epsilon$, $i$, $\theta^\prime$ (' amp_unit ')'], 'Interpreter','latex');

if plot_bad
    plot(tspan_plot, theta_prime_bad, 'LineWidth', lw_thin, 'Color', faint_colors(2,:));
end
h_eps   = plot(tspan_plot, epsilon_new, 'LineWidth', lw_thin, 'Color', colors(4,:));
h_incl  = plot(tspan_plot, incl_eph_Laplace, 'LineWidth', lw_thin, 'Color', colors(5,:));
h_theta = plot(tspan_plot, theta_prime, 'LineWidth', lw_thin, 'Color', colors(2,:));

if compute_lsfit
    plot(tspan_plot, iota + rho_lsfit, 'LineWidth', lw_thin, 'Color','g');
    plot(tspan_plot, iota + rho_truncated, 'LineWidth', lw_thin, 'Color','r');
end

if show_legend || strcmp(satellite_str,'callisto')
    lg = legend([h_eps, h_incl, h_theta], {sprintf('$\\epsilon$'), sprintf('$i$'), sprintf('$\\theta^\\prime$')}, ...
        'Interpreter','latex','Location','northeast');
    set(lg,'Box','off');
end

set_custom_yticks_td(0, epsilon_new, incl_eph_Laplace, theta_prime);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end


% =========================================================================
% TILE 2
% =========================================================================
nexttile(2); hold on
ylabel(['$\iota\sigma$ (' amp_unit ')'], 'Interpreter','latex');

if plot_bad
    plot(tspan_plot, Isigma_lib_bad, '-', 'LineWidth', lw_thin, 'Color', faint_colors(1,:));
end
h_sig = plot(tspan_plot, Isigma_lib, '-', 'LineWidth', lw_thin, 'Color', colors(1,:));

if compute_lsfit
    plot(tspan_plot, Isigma_lsfit, 'LineWidth', lw_thin, 'Color','g');
    plot(tspan_plot, Isigma_truncated, 'LineWidth', lw_thin, 'Color','r');
end

if show_legend || strcmp(satellite_str,'callisto')
    lg = legend(h_sig, {sprintf('$\\iota \\sigma$')}, 'Interpreter','latex','Location','northeast');
    set(lg,'Box','off');
end

set_custom_yticks_td(Isigma_lib);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end


% =========================================================================
% TILE 3
% =========================================================================
nexttile(3); hold on
xlabel(t_str,'Interpreter','latex');
ylabel(['$\tau$ (' amp_unit ')'], 'Interpreter','latex');

if plot_bad
    plot(tspan_plot, tau_lib_bad, '-', 'LineWidth', lw_thin, 'Color', faint_colors(3,:));
end
h_tau = plot(tspan_plot, tau_lib, '-', 'LineWidth', lw_thin, 'Color', colors(3,:));

if compute_lsfit
    plot(tspan_plot, tau_lsfit, 'LineWidth', lw_thin, 'Color','g');
    plot(tspan_plot, tau_truncated, 'LineWidth', lw_thin, 'Color','r');
end

if show_legend || strcmp(satellite_str,'callisto')
    lg = legend(h_tau, {sprintf('$\\tau$')}, 'Interpreter','latex','Location','northeast');
    set(lg,'Box','off');
end

set_custom_yticks_td(tau_lib);
xlim(xlim_vals);
if ~isempty(manual_xticks), xticks(manual_xticks); end


% =========================================================================
% TILE 4 (Spectrum)
% =========================================================================
if plot_lib_spectrum
    nexttile(4); hold on; grid on;
    xlabel('Frequency ($\mathrm{day}^{-1}$)', 'Interpreter', 'latex');
    ylabel(['Amplitude (' amp_unit ')'], 'Interpreter', 'latex');
    
    loglog(AFP_tau_bad(:,2)*day2tu, AFP_tau_bad(:,1),       '-', 'LineWidth', lw_thin, 'Color', faint_colors(3,:));
    loglog(AFP_Isigma_bad(:,2)*day2tu, AFP_Isigma_bad(:,1), '-', 'LineWidth', lw_thin, 'Color', faint_colors(2,:));
    loglog(AFP_rho_bad(:,2)*day2tu, AFP_rho_bad(:,1),       '-', 'LineWidth', lw_thin, 'Color', faint_colors(1,:));
    
    h_tau = loglog(AFP_tau(:,2)*day2tu, AFP_tau(:,1),       '-', 'LineWidth', lw_thin, 'Color', colors(3,:));
    h_sig = loglog(AFP_Isigma(:,2)*day2tu, AFP_Isigma(:,1), '-', 'LineWidth', lw_thin, 'Color', colors(2,:));
    h_rho = loglog(AFP_rho(:,2)*day2tu, AFP_rho(:,1),       '-', 'LineWidth', lw_thin, 'Color', colors(1,:));
    
    free_freq_lines(sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d, colors, lw_thin)
    
    xlim([2*1e-5, 20]);
    ylim([1e-12, 1e-1]);
    
    legend_lib_tile = legend([h_rho, h_sig, h_tau], legend_cell_lib, 'Interpreter', 'latex', 'Location', 'best');
    set(legend_lib_tile, 'Box', 'off');
end

export_AA_figure(fig_lib_tile, filename_lib_tile, ...
    wcm_half, hcm_half_2, fontsize, export_flag);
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