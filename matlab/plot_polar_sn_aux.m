function plot_polar_sn_aux(s_new, n_eph, tspan_y_new, ...
    frame, frame_Laplace, i_Laplace, j_Laplace, ...
    colors, lw_thin, satellite_str, show_legend, ...
    filename_snk, wcm_quarter, hcm_quarter_sqr, fontsize, export_flag, auto_zoom_polar)
% plot_spin_orbit_polar: Polar plot of spin axis and orbit normal precession
% Compares with Fig.3 of Rambaux & Williams (2011)
% -------------------------

% Handle optional argument for dynamic polar zooming
if nargin < 17
    auto_zoom_polar = false; % Default to applying dynamic limits
end

% Date String Generation (Filename Suffix)
% -------------------------
t_min = min(tspan_y_new);
t_max = max(tspan_y_new);

% Check if time is absolute (2035) or relative to J2000 (35)
if t_min < 1500
    base_year = 2000;
else
    base_year = 0;
end

% Calculate exact dates (Integer year + fractional days)
d_start = datetime(base_year + floor(t_min), 1, 1) + days((t_min - floor(t_min)) * 365.25);
d_end   = datetime(base_year + floor(t_max), 1, 1) + days((t_max - floor(t_max)) * 365.25);

% Create formatted suffix: _JAN2035_JUN2039
date_str_start = upper(string(d_start, 'MMMyyyy'));
date_str_end   = upper(string(d_end,   'MMMyyyy'));
date_suffix    = sprintf('_%s_%s', date_str_start, date_str_end);

% Append suffix to the incoming filename
filename_snk = [filename_snk, date_suffix];
fig_snk = figure;
marker_sz = 5; % Size of start/end markers

% Create figure and polar axes
ax = polaraxes(gcf);
hold(ax, 'on');

% Project vectors
if strcmp(frame, frame_Laplace)
    s_proj = s_new(:,1:2);
    n_proj = n_eph(:,1:2);
else
    s_proj(:,1) = s_new * i_Laplace;
    s_proj(:,2) = s_new * j_Laplace;
    n_proj(:,1) = n_eph * i_Laplace;
    n_proj(:,2) = n_eph * j_Laplace;
end

% Convert projections to polar coordinates
phi_s = atan2(s_proj(:,2), s_proj(:,1));
r_s   = sqrt(s_proj(:,1).^2 + s_proj(:,2).^2);
phi_n = atan2(n_proj(:,2), n_proj(:,1));
r_n   = sqrt(n_proj(:,1).^2 + n_proj(:,2).^2);

% Indices to plot
% idx_prec = 1:length(tspan_y_new);

% Indices to plot (safely capped to the shortest array to prevent index-out-of-bounds)
min_length = min([length(tspan_y_new), size(s_new, 1), size(n_eph, 1)]);
idx_prec = 1:min_length;

% Polar plots
polarplot(ax, phi_s(idx_prec), r_s(idx_prec), '-', ...
    'LineWidth', lw_thin, 'Color', colors(1,:), ...
    'DisplayName', '\boldmath$\omega$');
polarplot(ax, phi_n(idx_prec), r_n(idx_prec), '-', ...
    'LineWidth', lw_thin, 'Color', colors(2,:), ...
    'DisplayName', '\boldmath$\textit{n}$');

% Start/end markers
polarscatter(ax, phi_s(idx_prec(1)), r_s(idx_prec(1)), marker_sz, 'o', ...
    'MarkerFaceColor', colors(1,:), 'MarkerEdgeColor', 'k', ...
    'HandleVisibility', 'off');
polarscatter(ax, phi_s(idx_prec(end)), r_s(idx_prec(end)), marker_sz, 'd', ...
    'MarkerFaceColor', colors(1,:), 'MarkerEdgeColor', 'k', ...
    'HandleVisibility', 'off');

polarscatter(ax, phi_n(idx_prec(1)), r_n(idx_prec(1)), marker_sz, 'o', ...
    'MarkerFaceColor', colors(2,:), 'MarkerEdgeColor', 'k', ...
    'HandleVisibility', 'off');
polarscatter(ax, phi_n(idx_prec(end)), r_n(idx_prec(end)), marker_sz, 'd', ...
    'MarkerFaceColor', colors(2,:), 'MarkerEdgeColor', 'k', ...
    'HandleVisibility', 'off');

% Appearance settings
ax.ThetaDir = 'counterclockwise';
ax.ThetaZeroLocation = 'right';

if show_legend || strcmp(satellite_str, 'callisto')
    if ~auto_zoom_polar
        legend_snk = legend('Interpreter', 'latex', 'Location', 'southeastoutside');
        set(legend_snk, 'Units', 'Normalized', 'Position', [0.75 0.1 0.1 0.1]);     
    else
        legend_snk = legend('Interpreter', 'latex', 'Location', 'southeast');
    end
    set(legend_snk, 'Box', 'off');
end

% ---------------------------------------------------------
% --- NEW LOGIC: Dynamic Polar Limits & Custom Ticks ---
% ---------------------------------------------------------
if auto_zoom_polar
    % Combine all plotted angles and convert to degrees in [0, 360)
    all_phi = [phi_s(idx_prec); phi_n(idx_prec)];
    ang = mod(all_phi * 180 / pi, 360);
    tol = 1e-5; % Small tolerance for floating point comparisons
    
    % Check which quadrant or half-circle the data falls into
    if all(ang >= -tol & ang <= 90+tol)
        % Quadrant 1
        ax.ThetaLim = [0 90];
        ax.ThetaTick = [0 45 90];
        ax.ThetaTickLabel = {'$0$', '$\frac{\pi}{4}$', '$\frac{\pi}{2}$'};
    elseif all(ang >= 90-tol & ang <= 180+tol)
        % Quadrant 2
        ax.ThetaLim = [90 180];
        ax.ThetaTick = [90 135 180];
        ax.ThetaTickLabel = {'$\frac{\pi}{2}$', '$\frac{3\pi}{4}$', '$\pi$'};
    elseif all(ang >= 180-tol & ang <= 270+tol)
        % Quadrant 3
        ax.ThetaLim = [180 270];
        ax.ThetaTick = [180 225 270];
        ax.ThetaTickLabel = {'$\pi$', '$\frac{5\pi}{4}$', '$\frac{3\pi}{2}$'};
    elseif all(ang >= 270-tol | ang <= tol)
        % Quadrant 4 (Wraps around 360/0)
        ax.ThetaLim = [270 360];
        ax.ThetaTick = [270 315 360];
        ax.ThetaTickLabel = {'$\frac{3\pi}{2}$', '$\frac{7\pi}{4}$', '$2\pi$'};
    elseif all(ang >= -tol & ang <= 180+tol)
        % Top Half
        ax.ThetaLim = [0 180];
        ax.ThetaTick = [0 90 180];
        ax.ThetaTickLabel = {'$0$', '$\frac{\pi}{2}$', '$\pi$'};
    elseif all(ang >= 180-tol | ang <= tol)
        % Bottom Half (Wraps around 360/0)
        ax.ThetaLim = [180 360];
        ax.ThetaTick = [180 270 360];
        ax.ThetaTickLabel = {'$\pi$', '$\frac{3\pi}{2}$', '$2\pi$'};
    elseif all(ang >= 90-tol & ang <= 270+tol)
        % Left Half
        ax.ThetaLim = [90 270];
        ax.ThetaTick = [90 180 270];
        ax.ThetaTickLabel = {'$\frac{\pi}{2}$', '$\pi$', '$\frac{3\pi}{2}$'};
    elseif all(ang >= 270-tol | ang <= 90+tol)
        % Right Half (Wraps around 360/0)
        ax.ThetaLim = [-90 90];
        ax.ThetaTick = [-90 0 90];
        ax.ThetaTickLabel = {'$-\frac{\pi}{2}$', '$0$', '$\frac{\pi}{2}$'};
    else
        % Full Circle Fallback
        ax.ThetaLim = [0 360];
        ax.ThetaTick = [0 90 180 270];
        ax.ThetaTickLabel = {'$0$', '$\frac{\pi}{2}$', '$\pi$', '$\frac{3\pi}{2}$'};
    end
else
    % Full Circle (User-enforced)
    ax.ThetaLim = [0 360];
    ax.ThetaTick = [0 90 180 270];
    ax.ThetaTickLabel = {'$0$', '$\frac{\pi}{2}$', '$\pi$', '$\frac{3\pi}{2}$'};
end
ax.TickLabelInterpreter = 'latex';
% ---------------------------------------------------------

% R-axis settings
ax.RTickLabelRotation = 45;
ax.RAxisLocation = 135;

% Format R tick labels in scientific notation
r_ticks = ax.RTick;
ax.RTickLabel = arrayfun(@(x) ...
    ifelse(x == 0, '$0$', ...
    sprintf('$%.1i\\times10^{%d}$', ...
    round(x / 10^floor(log10(x))), floor(log10(x))) ), ...
    r_ticks, 'UniformOutput', false);

export_AA_figure(fig_snk, filename_snk, wcm_quarter, hcm_quarter_sqr, fontsize, export_flag);

end

%% Auxiliary inline function for the polar plot
function out = ifelse(cond, valTrue, valFalse)
if cond
    out = valTrue;
else
    out = valFalse;
end
end