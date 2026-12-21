function fig_conv = plot_convergence_history(conv_hist, max_iter, satellite_str, tu2s, laser_obs, fit_to_ephemeris, sp, export_flag, images_subfolder, iter_cutoff)
% PLOT_CONVERGENCE_HISTORY Genera i grafici diagnostici divisi per Frequenze Libere Accoppiate (Scala Lineare)
% iter_cutoff (opzionale): numero di iterazione massima da plottare.

    % Determina con precisione quante iterazioni sono state completate
    valid_x0_rows = sum(~isnan(conv_hist.x0_all(:,1)));
    n_iters_done = valid_x0_rows - 1;

    if n_iters_done < 1 || max_iter < 1
        warning('Iterazioni insufficienti. Grafico saltato.');
        fig_conv = [];
        return;
    end
    
    % Logica di troncamento del plot
    if nargin < 10 || isempty(iter_cutoff)
        n_iters_plot = n_iters_done;
    else
        n_iters_plot = min(n_iters_done, iter_cutoff);
    end
    
    if ismember(lower(satellite_str), {'ganymede', 'europa', 'io', 'callisto', 'moon', 'mercury', 'titan', 'enceladus'})
        sat_name_title = [upper(satellite_str(1)), lower(satellite_str(2:end))];
    else
        sat_name_title = satellite_str;
    end

    fig_conv = figure('Color', 'w', 'Name', sprintf('Convergence — %s', sat_name_title), ...
                      'Units', 'centimeters', 'Position', [2, 2, sp.dim.wcm_half, sp.dim.hcm_half_4]); 
                  
    colors = sp.style.colors; lw = sp.style.lw_main; fs = sp.dim.fontsize; ms = 3.5; 

    has_free_amp = ~laser_obs && ~fit_to_ephemeris && any(~isnan(conv_hist.free_amp(:)));

    if has_free_amp
        % 4 Subplot: Librazione, Precessione, Nutazione, Wobble
        tl = tiledlayout(4, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
        ax1 = nexttile(1); ax2 = nexttile(2); ax3 = nexttile(3); ax4 = nexttile(4);
        ax_vec = [ax1, ax2, ax3, ax4];
        
        fm_names_plot = {'\nu_{\mathrm{f},\psi^{\prime}}', '\nu_{\mathrm{f},\varphi^{\prime}}', ...
                         '\nu_{\mathrm{f},\theta^{\prime}}', '\nu_{\mathrm{f},\mathrm{w}_{-}}', '\nu_{\mathrm{f},\mathrm{w}_{+}}'};   % index 4 = wobble1 = n - nu_f,2 (w-), index 5 = wobble2 = n + nu_f,2 (w+)
        ang_labels  = {'\varphi', '\theta', '\psi'};
        ang_markers = {'o', 's', '^'}; 
        has_3D = (ndims(conv_hist.free_amp) == 3 && size(conv_hist.free_amp, 3) == 3);

        iter_vec_amp = 0 : n_iters_plot; 
        total_points = n_iters_plot + 1;

        tile_modes = {1, 2, 3, [4, 5]};
        tile_titles = {'Longitude Libration Mode', 'Free Precession Mode', 'Free Nutation Mode', 'Free Wobble Modes'};

        colors_idx = [3, 1, 2, 4, 5];

        for t = 1:4
            ax = ax_vec(t);
            hold(ax, 'on'); box(ax, 'off');
            
            modes_to_plot = tile_modes{t};
            max_val_tile = 0; % Inizializza il picco massimo per questo specifico subplot
            
            for fm = modes_to_plot
                for ang = 1:3
                    if has_3D
                        amp_series = conv_hist.free_amp(1:total_points, fm, ang) * 1e6;
                    else
                        if ang == 1
                            amp_series = conv_hist.free_amp(1:total_points, fm) * 1e6;
                        else
                            amp_series = NaN(1, total_points);
                        end
                    end
                    
                    if any(~isnan(amp_series)) && any(amp_series >= 0)
                        lbl = sprintf('$%s \\ (%s)$', fm_names_plot{fm}, ang_labels{ang});
                        
                        plot(ax, iter_vec_amp, amp_series, ['-', ang_markers{ang}], 'Color', colors(colors_idx(fm),:), ...
                            'DisplayName', lbl, 'LineWidth', lw, 'MarkerSize', ms, 'MarkerFaceColor', 'w');
                        
                        % Trova il massimo assoluto plottato in questa serie
                        max_val_tile = max([max_val_tile; abs(amp_series(:))], [], 'omitnan');
                    end
                end
            end
            
            ylabel(ax, 'Amp. ($\mu\mathrm{rad}$)', 'Interpreter', 'latex', 'FontSize', fs);
            set_axis_ticks(ax, n_iters_plot, fs);
            
            % --- SELEZIONE AUTOMATICA DELL'ESPONENTE PER IL SUBPLOT ---
            if max_val_tile > 0
                exp_val = floor(log10(max_val_tile));
                if abs(exp_val) >= 2 % Applica l'esponente solo se l'ordine è >= 100 o <= 0.01
                    ax.YAxis.Exponent = exp_val;
                else
                    ax.YAxis.Exponent = 0; % Forza la visualizzazione normale (lineare pulita)
                end
            end
            
            ytickangle(ax, 90); % Ruota i numeri dell'asse Y per salvare spazio
            
            if t < 4
                xticklabels(ax, {});
            else
                xlabel(ax, 'Iteration', 'Interpreter', 'latex', 'FontSize', fs);
            end
            
            if t == 4
                lgd = legend(ax, 'Location', 'northeast', 'Interpreter', 'latex', 'FontSize', fs-1, 'NumColumns', 2);
            else
                lgd = legend(ax, 'Location', 'northeast', 'Interpreter', 'latex', 'FontSize', fs-1);
            end
            
            lgd.Box = 'off';

            % Reduce the width of the legend line icons from 30 to 10
            lgd.ItemTokenSize = [10, 18]; 
        end
        linkaxes(ax_vec, 'x');

    else
        % FALLBACK: Delta x0 e RMS troncati con esponente dinamico autonomo
        clf(fig_conv); 
        tl = tiledlayout(fig_conv, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
        
        % Subplot Fallback 1
        ax1 = nexttile(1); hold on; box off;
        iter_vec_dx = 1 : n_iters_plot; 
        delta_x0 = conv_hist.dx0_norm(2 : n_iters_plot + 1); 
        plot(ax1, iter_vec_dx, delta_x0, '-o', 'Color', colors(1,:), 'LineWidth', lw, 'MarkerSize', ms);
        ylabel(ax1, '$\|\Delta x_0\|_2 \ (\mathrm{rad})$', 'Interpreter', 'latex', 'FontSize', fs);
        title(ax1, sprintf('%s: Convergence History Fallback', sat_name_title), 'Interpreter', 'latex', 'FontSize', fs);
        set_axis_ticks(ax1, n_iters_plot, fs);
        ytickangle(ax1, 90);
        
        max_val1 = max(abs(delta_x0), [], 'omitnan');
        if max_val1 > 0
            exp_val1 = floor(log10(max_val1));
            if abs(exp_val1) >= 2, ax1.YAxis.Exponent = exp_val1; else, ax1.YAxis.Exponent = 0; end
        end
        xticklabels(ax1, {});
        
        % Subplot Fallback 2
        ax2 = nexttile(2); hold on; box off;
        iter_vec_rms = 0 : n_iters_plot;
        rms_series = conv_hist.rms_OC(1 : n_iters_plot + 1); 
        plot(ax2, iter_vec_rms, rms_series, '-s', 'Color', colors(2,:), 'LineWidth', lw, 'MarkerSize', ms);
        % conv_hist.rms_OC is a range residual in DU for laser runs, and an
        % angle in rad only for the fit-to-ephemeris mode. It was labelled
        % 'rad' in both cases.
        ylabel(ax2, 'RMS O-C $(\mathrm{rad})$', 'Interpreter', 'latex', 'FontSize', fs);
        xlabel(ax2, 'Iteration', 'Interpreter', 'latex', 'FontSize', fs);
        set_axis_ticks(ax2, n_iters_plot, fs);
        ytickangle(ax2, 90);
        
        max_val2 = max(abs(rms_series), [], 'omitnan');
        if max_val2 > 0
            exp_val2 = floor(log10(max_val2));
            if abs(exp_val2) >= 2, ax2.YAxis.Exponent = exp_val2; else, ax2.YAxis.Exponent = 0; end
        end
        linkaxes([ax1, ax2], 'x');
    end

    
    if export_flag && ~isempty(images_subfolder)
        % Build the convergence-plot name with the same scheme as the other
        % exported figures, by reusing the suffix already applied to
        % sp.file.snk in MAIN_TRIBITES (epoch range and ocean/no-ocean tag).
        % Falls back to the plain "<satellite>_convergence" name.
        if isfield(sp, 'file') && isfield(sp.file, 'snk') && ~isempty(sp.file.snk)
            [~, snk_name] = fileparts(sp.file.snk);
            conv_name = strrep(snk_name, '_snk', '_convergence');
        else
            conv_name = sprintf('%s_convergence', satellite_str);
        end
        conv_fig_path = fullfile(images_subfolder, conv_name);

        if exist('export_AA_figure', 'file')
            export_AA_figure(fig_conv, conv_fig_path, sp.dim.wcm_half, sp.dim.hcm_half_4, sp.dim.fontsize, export_flag);
        else
            % print(fig_conv, conv_fig_path, '-dpng', '-r300');
        end
    end


    % if export_flag && ~isempty(images_subfolder)
    %     conv_fig_path = fullfile(images_subfolder, sprintf('%s_convergence', satellite_str));
    %     if exist('export_AA_figure', 'file')
    %         export_AA_figure(fig_conv, conv_fig_path, sp.dim.wcm_half, sp.dim.hcm_half_4, sp.dim.fontsize, export_flag);
    %     else
    %         % print(fig_conv, conv_fig_path, '-dpng', '-r300');
    %     end
    % end
    
end

function set_axis_ticks(ax, n_iters_plot, fs)
    ax.FontSize = fs;
    ax.TickLabelInterpreter = 'latex';
    ax.XLim = [-0.3, n_iters_plot + 0.3]; 
    if n_iters_plot <= 15
        ax.XTick = 0:n_iters_plot;
    else
        ax.XTick = unique(round(linspace(0, n_iters_plot, 6))); 
    end
end

