function fig_gamma_tile = plot_euler_spectrum( ...
    AFP_1, AFP_2, AFP_3, ...
    AFP_1_bad, AFP_2_bad, AFP_3_bad, ...
    amp_unit, day2tu, ...
    colors, faint_colors, lw_thin, ...
    satellite_str, ...
    filename_gamma_tile, wcm_half, hcm_half_1, fontsize, export_flag, ...
    varargin)
%--------------------------------------------------------------------------
% Plot amplitudes of gamma components (phi, theta, psi)
%
% Optional inputs via varargin (same semantics as script variables):
%   compute_lsfit
%   AFP_3_lsfft
%   plot_freq_markers
%   AFP_guess
%   AFP_3_lsfit
%   sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d
%   sigma_free_wobble1_d, sigma_free_wobble2_d
%--------------------------------------------------------------------------

% -------------------------
% Defaults
% -------------------------
compute_lsfit       = false;
plot_freq_markers   = false;

% -------------------------
% Optional arguments
% -------------------------
k = 1;
if numel(varargin) >= k
    compute_lsfit = varargin{k}; k = k + 1;
end

if compute_lsfit
    AFP_3_lsfft = varargin{k}; k = k + 1;
end

if numel(varargin) >= k
    plot_freq_markers = varargin{k}; k = k + 1;
end

if plot_freq_markers
    AFP_guess     = varargin{k}; k = k + 1;
    AFP_3_lsfit   = varargin{k}; k = k + 1;
end

sigma_free_prec_d     = varargin{k}; k = k + 1;
sigma_free_nut_d      = varargin{k}; k = k + 1;
sigma_free_lib_d      = varargin{k}; k = k + 1;
sigma_free_wobble1_d  = varargin{k}; k = k + 1;
sigma_free_wobble2_d  = varargin{k};

% =========================================================================
% Figure
% =========================================================================
legend_cell = {sprintf('$\\varphi$'), ...
               sprintf('$\\theta$'), ...
               sprintf('$\\psi$')};

fig_gamma_tile = figure;
tiledlayout(1,1);

nexttile(1); hold on
xlabel('Frequency ($\mathrm{day}^{-1}$)', 'Interpreter','latex');
ylabel(['Amplitude (' amp_unit ')'], 'Interpreter','latex');

% -------------------------------------------------------------------------
% IAU initial conditions
% -------------------------------------------------------------------------
loglog(AFP_3_bad(:,2)*day2tu, AFP_3_bad(:,1), '-', ...
    'LineWidth', lw_thin, 'Color', faint_colors(3,:));
loglog(AFP_2_bad(:,2)*day2tu, AFP_2_bad(:,1), '-', ...
    'LineWidth', lw_thin, 'Color', faint_colors(2,:));
loglog(AFP_1_bad(:,2)*day2tu, AFP_1_bad(:,1), '-', ...
    'LineWidth', lw_thin, 'Color', faint_colors(1,:));

% -------------------------------------------------------------------------
% Corrected initial conditions
% -------------------------------------------------------------------------
h3 = loglog(AFP_3(:,2)*day2tu, AFP_3(:,1), '-', ...
    'LineWidth', lw_thin, 'Color', colors(3,:));
h2 = loglog(AFP_2(:,2)*day2tu, AFP_2(:,1), '-', ...
    'LineWidth', lw_thin, 'Color', colors(2,:));
h1 = loglog(AFP_1(:,2)*day2tu, AFP_1(:,1), '-', ...
    'LineWidth', lw_thin, 'Color', colors(1,:));

% -------------------------------------------------------------------------
% Least-squares fit
% -------------------------------------------------------------------------
if compute_lsfit
    loglog(AFP_3_lsfft(:,2)*day2tu, AFP_3_lsfft(:,1), '-', ...
        'LineWidth', lw_thin, 'Color','g');
end

% -------------------------------------------------------------------------
% Frequency markers
% -------------------------------------------------------------------------
if plot_freq_markers
    for j = 1:size(AFP_guess,1)
        plot(AFP_guess(j,2)*day2tu, AFP_guess(j,1), ...
            'k*', 'MarkerFaceColor','none');
    end
    for j = 1:size(AFP_3_lsfit,1)
        plot(AFP_3_lsfit(j,2)*day2tu, AFP_3_lsfit(j,1), ...
            'r*', 'MarkerFaceColor','none');
    end
end

% -------------------------------------------------------------------------
% Free-frequency lines
% -------------------------------------------------------------------------
free_freq_lines( ...
    sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, ...
    sigma_free_wobble1_d, sigma_free_wobble2_d, ...
    colors, lw_thin)

xlim_freq = [4e-6, 20];
ylim_freq = [1e-11, 1e-1];
set_custom_yticks_fd(xlim_freq, ylim_freq);

%if strcmp(satellite_str,'callisto')
    lg = legend([h1 h2 h3], legend_cell, ...
        'Interpreter','latex','Location','best');
    set(lg,'Box','off');
% end

% -------------------------------------------------------------------------
% Export
% -------------------------------------------------------------------------
export_AA_figure(fig_gamma_tile, filename_gamma_tile, ...
    wcm_half, hcm_half_1, fontsize, export_flag);

end






%{
       %% Fig. dgamma
        plot_dgamma = false;
        if plot_dgamma

            fig_dgamma_tile = figure;
            tiledlayout(2,1); % (n,m): n rows, m columns

            nexttile(1);
            hold on
            xlabel('$t$ (years)');
            ylabel(['$\dot{\gamma}$ (' amp_unit '/day)'], 'Interpreter', 'latex');
            grid off

            nexttile(2);
            hold on
            xlabel('Frequency ($\mathrm{day}^{-1}$)', 'Interpreter', 'latex');
            ylabel(['Amplitude (' amp_unit '/day)'], 'Interpreter', 'latex');
            grid on;

            % Plot \dot{\gamma}
            nexttile(1);
            hold on

            % corrected i.c.
            plot(tspan_y_new, X_gamma_new(:,6),      '-', 'LineWidth', lw_thin, 'Color', colors(3,:));
            plot(tspan_y_new, X_gamma_new(:,5),      '-', 'LineWidth', lw_thin, 'Color', colors(2,:));
            plot(tspan_y_new, X_gamma_new(:,4),      '-', 'LineWidth', lw_thin, 'Color', colors(1,:));

            % plot(tspan_y, X_gamma_rad_lsfit_filter(:,6),  '-', 'LineWidth', lw_thin, 'Color', 'g');

            set_custom_yticks_td(X_gamma_new(:,4), X_gamma_new(:,5), X_gamma_new(:,6))


            % Plot amplitudes of \dot\{gamma}
            nexttile(2);
            hold on;

            % from corrected i.c.
            loglog(AFP_4(:,2)*day2tu, AFP_4(:,1), '-', 'LineWidth', lw_thin, 'Color', colors(1,:));
            loglog(AFP_5(:,2)*day2tu, AFP_5(:,1), '-', 'LineWidth', lw_thin, 'Color', colors(2,:));
            loglog(AFP_6(:,2)*day2tu, AFP_6(:,1), '-', 'LineWidth', lw_thin, 'Color', colors(3,:));


            if plot_freq_markers
                for j = 1:length(AFP_d_guess(:,1)); plot(AFP_d_guess(j,2)*24, AFP_d_guess(j,1), 'k*', 'MarkerFaceColor', 'none'); end
                %for j = 1:length(AFP_peaks_dz(:,1)); plot(AFP_peaks_dz(j,2)*24, AFP_peaks_dz(j,1), 'r*', 'MarkerFaceColor', 'none'); end
            end

            % Add free frequencies lines
            free_freq_lines(sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d, colors, lw_thin)


            xlim_freq = [2*1e-5, 20];
            ylim_freq = [10^(-13), 10^(-4)];
            set_custom_yticks_fd(xlim_freq, ylim_freq);


            filename_dgamma_tile = fullfile(images_subfolder, sprintf('%s_dgamma_tile', satellite_str));
            export_AA_figure(fig_dgamma_tile, filename_dgamma_tile, wcm_half, hcm_half_2, fontsize, export_flag);
        end
%}