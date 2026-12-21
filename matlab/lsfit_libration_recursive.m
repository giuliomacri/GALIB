function [AFP_fit, s_t_fit, s_t_filtered, poly_fit, s_t_truncated, AFP_removed] = lsfit_libration_recursive(s_t, AFP_guess, tspan, f_remove, verbose, poly_guess, max_iter_lsfit, num_iter_residual, num_freq_trunc, max_disc_pct)
% LSFIT_LIBRATION_RECURSIVE Residual fitting variant accumulating polynomial fits
%
% Inputs:
%   s_t               : Input signal vector (residual/observations)
%   AFP_guess         : Initial guess matrix [Amp, Freq, Phase] from FFT
%   tspan             : Time vector corresponding to s_t
%   f_remove          : Frequencies to filter out (free librations)
%   verbose           : Boolean for printing diagnostics
%   poly_guess        : Initial coefficients for polynomial fit (optional)
%   max_iter_lsfit    : Max iterations for lsqcurvefit (Stage 2)
%   num_iter_residual : Number of recursive loops on residuals
%   num_freq_trunc    : Number of top frequencies to keep in truncated output
%   max_disc_pct      : [Opzionale] Scostamento percentuale massimo ammesso SUL PERIODO.
%                       Può essere uno scalare (es. 2.0 per 2% fisso) o un vettore 
%                       della stessa lunghezza di f_remove per tolleranze variabili.

    % --- 1. Gestione Ingressi Opzionali e Default ---
    if nargin < 4 || isempty(f_remove), f_remove = []; end
    if nargin < 5, verbose = true; end
    if nargin < 6, poly_guess = []; end 
    if nargin < 7, max_iter_lsfit = 25; end
    if nargin < 8, num_iter_residual = 1; end
    if nargin < 9, num_freq_trunc = 0; end
    if nargin < 10 || isempty(max_disc_pct), max_disc_pct = [5, 5, 5, 5, 5]; end % Default a 2% lib, prec, nut, w-, w+

    % Gestione smart delle tolleranze variabili
    if ~isempty(f_remove)
        if isscalar(max_disc_pct)
            max_disc_pct = repmat(max_disc_pct, length(f_remove), 1);
        elseif length(max_disc_pct) ~= length(f_remove)
            error('[LSFIT] Errore: max_disc_pct deve essere uno scalare o un vettore lungo quanto f_remove.');
        end
    end

    include_poly = ~isempty(poly_guess);

    % Impostazioni FFT interna per i residui
    num_freq_fit_res = 6;
    do_detrend_log = false;
    min_peak_prominence = 1e-7;
    min_period_diff = 0.0001;

    s_t = s_t(:);
    tspan = tspan(:)';
    dt = abs(tspan(2) - tspan(1));
    Fs = 1/dt;

    % --- 2. Calcolo Tolleranza Fisica (Limite di Rayleigh) ---
    T_span_total = max(tspan) - min(tspan);
    f_rayleigh = 1 / T_span_total;
    safe_freq_tol = 1.5 * f_rayleigh; 

    if verbose
        fprintf('\n[LSFIT] Recursive least squares fit started.\n');
        fprintf('  > Signal span: %.2f days | Rayleigh resolution limit (df): %e\n', T_span_total/24, f_rayleigh);
        if isscalar(max_disc_pct) || isempty(max_disc_pct)
            fprintf('  > Max allowed period discrepancy: %.2f%%\n', max_disc_pct(1));
        else
            fprintf('  > Max allowed period discrepancy: Dynamic Vector Applied\n');
        end
    end

    % --- 3. Iniezione Intelligente delle Frequenze Libere Mancanti ---
    if ~isempty(f_remove)
        f_targets = unique(f_remove(:)); 
        seed_amp = 1e-8;                 
        
        for k = 1:length(f_targets)
            f_target = f_targets(k);
            if isempty(AFP_guess)
                min_dist = inf;
            else
                min_dist = min(abs(AFP_guess(:,2) - f_target));
            end
            
            if min_dist >= safe_freq_tol
                AFP_guess = [AFP_guess; seed_amp, f_target, 0];
            end
        end
    end

    % --- 4. Setup Opzioni lsqcurvefit ---
    opts_stage1 = optimoptions('lsqcurvefit', 'Display', 'off', 'TolFun', 1e-12, 'TolX', 1e-30, ...
        'MaxIterations', 5, 'MaxFunctionEvaluations', 5000, 'Algorithm', 'interior-point');
    opts_stage2 = optimoptions('lsqcurvefit', 'Display', 'off', 'TolFun', 1e-12, 'TolX', 1e-30, ...
        'MaxIterations', max_iter_lsfit, 'MaxFunctionEvaluations', 5000, 'Algorithm', 'interior-point');

    AFP_cumulative = []; 
    poly_cumulative = zeros(size(poly_guess(:))); 
    residual_signal = s_t;

    % --- 5. Loop Principale di Fit Ricorsivo sui Residui ---
    for iter = 1:num_iter_residual
        num_freq_fit = size(AFP_guess, 1);
        if num_freq_fit == 0, break; end

        poly_guess_iter = [];
        if include_poly, poly_guess_iter = poly_cumulative; end

        % STAGE 1
        initial_params_stage1 = [AFP_guess(:,1); AFP_guess(:,3)];
        if include_poly, initial_params_stage1 = [initial_params_stage1; poly_guess_iter]; end
        stage1_params = lsqcurvefit(@(p,x) model_stage1(p,x,AFP_guess,include_poly), ...
            initial_params_stage1, tspan, residual_signal, [], [], opts_stage1);
        AP_fit_stage1 = reshape(stage1_params(1:2*num_freq_fit), num_freq_fit, 2);
        poly_stage1 = [];
        if include_poly, poly_stage1 = stage1_params(2*num_freq_fit+1:end); end

        % STAGE 2
        initial_params_stage2 = [AP_fit_stage1(:,1); AFP_guess(:,2); AP_fit_stage1(:,2)];
        if include_poly, initial_params_stage2 = [initial_params_stage2; poly_stage1]; end
        stage2_params = lsqcurvefit(@(p,x) model_stage2(p,x,num_freq_fit,include_poly), ...
            initial_params_stage2, tspan, residual_signal, [], [], opts_stage2);

        AFP_fit_iter = reshape(stage2_params(1:3*num_freq_fit), num_freq_fit, 3);
        poly_fit_iter = [];
        if include_poly, poly_fit_iter = stage2_params(3*num_freq_fit+1:end); end

        AFP_cumulative = [AFP_cumulative; AFP_fit_iter];
        if include_poly, poly_cumulative = poly_cumulative + poly_fit_iter; end

        fitted_iter = sum(AFP_fit_iter(:,1) .* sin(2*pi*AFP_fit_iter(:,2).*tspan + AFP_fit_iter(:,3)), 1)';
        poly_part_iter = zeros(size(fitted_iter));
        if include_poly, poly_part_iter = polyval(poly_fit_iter, tspan)'; end

        residual_signal = residual_signal - fitted_iter - poly_part_iter;
        [~, AFP_peaks_res] = fft_libration(residual_signal, Fs, num_freq_fit_res, do_detrend_log, min_peak_prominence, min_period_diff);
        AFP_guess = AFP_peaks_res;
    end

    % --- 6. Rifinimento Globale Finale ---
    N_all = size(AFP_cumulative, 1);
    if num_iter_residual > 1
        if isempty(AFP_cumulative) || size(AFP_cumulative, 2) < 3
            AFP_fit = []; AFP_removed = []; poly_fit = poly_cumulative;
            if include_poly, poly_part = polyval(poly_fit, tspan)'; else, poly_part = zeros(length(tspan), 1); end
            s_t_fit = poly_part; s_t_filtered = poly_part; s_t_truncated = poly_part;
            return; 
        end
        initial_params_stage2_final = [AFP_cumulative(:,1); AFP_cumulative(:,2); AFP_cumulative(:,3)];
        if include_poly, initial_params_stage2_final = [initial_params_stage2_final; poly_cumulative(:)]; end
        stage2_params_final = lsqcurvefit(@(p,x) model_stage2(p,x,N_all,include_poly), ...
            initial_params_stage2_final, tspan, s_t, [], [], opts_stage2);
        AFP_cumulative = reshape(stage2_params_final(1:3*N_all), N_all, 3);
        if include_poly, poly_cumulative = stage2_params_final(3*N_all+1:end); else, poly_cumulative = []; end
    end
    poly_fit = poly_cumulative;

    % --- 7. Post-Processing ---
    [~, idx_sort] = sort(abs(AFP_cumulative(:,1)), 'descend');
    AFP_cumulative = AFP_cumulative(idx_sort, :);
    a_fit = AFP_cumulative(:,1); f_fit = AFP_cumulative(:,2); phi_fit = AFP_cumulative(:,3);

    neg_idx = a_fit < 0; a_fit(neg_idx) = -a_fit(neg_idx); phi_fit(neg_idx) = phi_fit(neg_idx) + pi;
    neg_freq_idx = f_fit < 0; f_fit(neg_freq_idx) = -f_fit(neg_freq_idx); phi_fit(neg_freq_idx) = pi - phi_fit(neg_freq_idx);
    phi_fit = wrapTo2Pi(phi_fit);
    AFP_fit = [a_fit, f_fit, phi_fit];

    % --- 8. Ricostruzione Segnali ---
    sinusoid_part = sum(a_fit .* sin(2*pi*f_fit.*tspan + phi_fit), 1)';
    poly_part = zeros(size(sinusoid_part));
    if include_poly, poly_part = polyval(poly_fit, tspan)'; end
    s_t_fit = sinusoid_part + poly_part;

    if num_freq_trunc > 0
        N_trunc = min(num_freq_trunc, N_all);
        sinusoid_part_trunc = sum(a_fit(1:N_trunc) .* sin(2*pi*f_fit(1:N_trunc).*tspan + phi_fit(1:N_trunc)), 1)';
        s_t_truncated = sinusoid_part_trunc + poly_part;
    else
        s_t_truncated = zeros(size(s_t_fit));
    end

    % --- 9. MAPPATURA, FILTRAGGIO E TOOL DI TOLLERANZA PERCENTUALE SUI PERIODI ---
    if isempty(f_remove)
        s_t_filtered = s_t_fit;
        AFP_removed = []; 
    else
        keep_idx = true(length(f_fit), 1); 
        AFP_removed = zeros(length(f_remove), 3); 
        f_fit_work = f_fit; 
        
        % Vettori di supporto temporanei per stampare la diagnostica corretta
        disc_print = zeros(length(f_remove), 1);
        f_id_print = zeros(length(f_remove), 1);
        amp_print = zeros(length(f_remove), 1);
        status_print = cell(length(f_remove), 1);
        
        for k = 1:length(f_remove)
            f_target = f_remove(k);
            [min_diff, closest_idx] = min(abs(f_fit_work - f_target));
            
            if min_diff < safe_freq_tol
                % --- MODIFICA: Calcola lo scostamento percentuale SUL PERIODO ---
                T_target = 1 / f_target;
                T_id = 1 / f_fit_work(closest_idx);
                current_disc = (T_id - T_target) / T_target * 100;
                
                f_id_print(k) = f_fit(closest_idx);
                disc_print(k) = current_disc;
                amp_print(k) = a_fit(closest_idx) * 1e6; % Memorizza l'ampiezza per la tabella
                
                % DOPPIO CONTROLLO: Limite di Rayleigh AND Tolleranza Percentuale Dinamica
                if abs(current_disc) <= max_disc_pct(k)
                    keep_idx(closest_idx) = false; % OK, RIMOZIONE APPROVATA
                    AFP_removed(k, :) = [a_fit(closest_idx), f_fit(closest_idx), phi_fit(closest_idx)];
                    status_print{k} = '  FOUND';
                    f_fit_work(closest_idx) = Inf; % Blocca accoppiamenti multipli
                else
                    % TRATTATO COME UN FALSO POSITIVO: Troppo lontano in %
                    AFP_removed(k, :) = [0, f_target, 0]; 
                    status_print{k} = 'REJECT'; 
                end
            else
                % Nessun picco nel limite di Rayleigh
                AFP_removed(k, :) = [0, f_target, 0];
                f_id_print(k) = f_target; 
                disc_print(k) = 0;
                amp_print(k) = 0;
                status_print{k} = 'NO PEAK';
            end
        end
        
        % Generazione del segnale filtrato escludendo solo i picchi VALIDATI
        a_k = a_fit(keep_idx); a_k = a_k(:);
        f_k = f_fit(keep_idx); f_k = f_k(:);
        phi_k = phi_fit(keep_idx); phi_k = phi_k(:);
        
        if isempty(a_k)
            filtered_sinusoid = zeros(numel(tspan), 1);
        else
            filtered_sinusoid = sum(a_k .* sin(2*pi*f_k.*tspan(:)' + phi_k), 1)';
        end
        s_t_filtered = filtered_sinusoid + poly_part;

        % --- STAMPA DELLA TABELLA DIAGNOSTICA INTERNA AGGIORNATA ---
        fprintf('\n  ╠════════════════════════════════════════════════════════════════════════════════════════════════╣\n');
        fprintf('  ║  INTERNAL Free Mode Diagnostics (Period-Based Dynamic Check)                                   ║\n');
        fprintf('  ║  Mode                Amp (µrad)     f_id (h^-1)     f_th (h^-1)   Disc. T(%%)  Max(%%)   Status ║\n');
        fprintf('  ║  ----------------    ----------  --------------  --------------  ----------  ------  ------- ║\n');
        
        hardcoded_names = {'\nu_{f,\psi} lib', '\nu_{f,\phi} prec', '\nu_{f,\theta} nut', '\nu_{f,w-}', '\nu_{f,w+}'};
        
        for k = 1:length(f_remove)
            if k <= length(hardcoded_names)
                m_name = hardcoded_names{k};
            else
                m_name = sprintf('Mode %d', k);
            end
            if length(m_name) > 16, m_name = m_name(1:16); end 
            
            f_th_h = f_remove(k) / 24;
            f_id_h = f_id_print(k) / 24;
            
            fprintf('  ║  %-16s    %10.4f  %14.8f  %14.8f  %+10.4f  %6.1f  %7s ║\n', ...
                    m_name, amp_print(k), f_id_h, f_th_h, disc_print(k), max_disc_pct(k), status_print{k});
        end
        fprintf('  ╚════════════════════════════════════════════════════════════════════════════════════════════════╝\n');
    end

    % --- 10. Diagnostica Estesa Globale ---
    if verbose
        T_fit_d = 1./f_fit/24;
        results_table = table(T_fit_d, a_fit, f_fit, phi_fit, ...
            'VariableNames', {'Period_days', 'Amplitude_rad', 'Freq_hr_1', 'Phase_rad'});
        disp('  > Final Fitted Frequency Components:')
        disp(results_table)
    end
end

% --- Funzioni Modello ausiliarie ---
function y = model_stage1(p, t, AFP_fixed, include_poly)
    N = size(AFP_fixed, 1);
    A = p(1:N); phi = p(N+1:2*N);
    y = sum(A .* sin(2*pi*AFP_fixed(:,2).*t + phi), 1);
    if include_poly, y = y + polyval(p(2*N+1:end), t); end
    y = y(:);
end

function y = model_stage2(p, t, Nfreq, include_poly)
    A = p(1:Nfreq); f = p(Nfreq+1:2*Nfreq); phi = p(2*Nfreq+1:3*Nfreq);
    y = sum(A .* sin(2*pi*f.*t + phi), 1);
    if include_poly, y = y + polyval(p(3*Nfreq+1:end), t); end
    y = y(:);
end

%{
function [AFP_fit, s_t_fit, s_t_filtered, poly_fit, s_t_truncated, AFP_removed] = lsfit_libration_recursive(s_t, AFP_guess, tspan, f_remove, verbose, poly_guess, max_iter_lsfit, num_iter_residual, num_freq_trunc, max_disc_pct)
% LSFIT_LIBRATION_RECURSIVE Residual fitting variant accumulating polynomial fits
%
% Inputs:
%   ... (gli altri rimangono identici) ...
%   max_disc_pct      : [Opzionale] Scostamento percentuale massimo ammesso (es. 2.0 per 2%)

    % --- 1. Gestione Ingressi Opzionali e Default ---
    if nargin < 4 || isempty(f_remove), f_remove = []; end
    if nargin < 5, verbose = true; end
    if nargin < 6, poly_guess = []; end 
    if nargin < 7, max_iter_lsfit = 25; end
    if nargin < 8, num_iter_residual = 1; end
    if nargin < 9, num_freq_trunc = 0; end
    if nargin < 10 || isempty(max_disc_pct), max_disc_pct = 2.0; end % Default a 2%

    include_poly = ~isempty(poly_guess);

    % Impostazioni FFT interna per i residui
    num_freq_fit_res = 6;
    do_detrend_log = false;
    min_peak_prominence = 1e-7;
    min_period_diff = 0.0001;

    s_t = s_t(:);
    tspan = tspan(:)';
    dt = abs(tspan(2) - tspan(1));
    Fs = 1/dt;

    % --- 2. Calcolo Tolleranza Fisica (Limite di Rayleigh) ---
    T_span_total = max(tspan) - min(tspan);
    f_rayleigh = 1 / T_span_total;
    safe_freq_tol = 1.5 * f_rayleigh; 

    if verbose
        fprintf('\n[LSFIT] Recursive least squares fit started.\n');
        fprintf('  > Signal span: %.2f days | Rayleigh resolution limit (df): %e\n', T_span_total/24, f_rayleigh);
        fprintf('  > Max allowed frequency discrepancy: %.2f%%\n', max_disc_pct);
    end

    % --- 3. Iniezione Intelligente delle Frequenze Libere Mancanti ---
    if ~isempty(f_remove)
        f_targets = unique(f_remove(:)); 
        seed_amp = 1e-8;                 
        
        for k = 1:length(f_targets)
            f_target = f_targets(k);
            if isempty(AFP_guess)
                min_dist = inf;
            else
                min_dist = min(abs(AFP_guess(:,2) - f_target));
            end
            
            if min_dist >= safe_freq_tol
                AFP_guess = [AFP_guess; seed_amp, f_target, 0];
            end
        end
    end

    % --- 4. Setup Opzioni lsqcurvefit ---
    opts_stage1 = optimoptions('lsqcurvefit', 'Display', 'off', 'TolFun', 1e-12, 'TolX', 1e-30, ...
        'MaxIterations', 5, 'MaxFunctionEvaluations', 5000, 'Algorithm', 'interior-point');
    opts_stage2 = optimoptions('lsqcurvefit', 'Display', 'off', 'TolFun', 1e-12, 'TolX', 1e-30, ...
        'MaxIterations', max_iter_lsfit, 'MaxFunctionEvaluations', 5000, 'Algorithm', 'interior-point');

    AFP_cumulative = []; 
    poly_cumulative = zeros(size(poly_guess(:))); 
    residual_signal = s_t;

    % --- 5. Loop Principale di Fit Ricorsivo sui Residui ---
    for iter = 1:num_iter_residual
        num_freq_fit = size(AFP_guess, 1);
        if num_freq_fit == 0, break; end

        poly_guess_iter = [];
        if include_poly, poly_guess_iter = poly_cumulative; end

        % STAGE 1
        initial_params_stage1 = [AFP_guess(:,1); AFP_guess(:,3)];
        if include_poly, initial_params_stage1 = [initial_params_stage1; poly_guess_iter]; end
        stage1_params = lsqcurvefit(@(p,x) model_stage1(p,x,AFP_guess,include_poly), ...
            initial_params_stage1, tspan, residual_signal, [], [], opts_stage1);
        AP_fit_stage1 = reshape(stage1_params(1:2*num_freq_fit), num_freq_fit, 2);
        poly_stage1 = [];
        if include_poly, poly_stage1 = stage1_params(2*num_freq_fit+1:end); end

        % STAGE 2
        initial_params_stage2 = [AP_fit_stage1(:,1); AFP_guess(:,2); AP_fit_stage1(:,2)];
        if include_poly, initial_params_stage2 = [initial_params_stage2; poly_stage1]; end
        stage2_params = lsqcurvefit(@(p,x) model_stage2(p,x,num_freq_fit,include_poly), ...
            initial_params_stage2, tspan, residual_signal, [], [], opts_stage2);

        AFP_fit_iter = reshape(stage2_params(1:3*num_freq_fit), num_freq_fit, 3);
        poly_fit_iter = [];
        if include_poly, poly_fit_iter = stage2_params(3*num_freq_fit+1:end); end

        AFP_cumulative = [AFP_cumulative; AFP_fit_iter];
        if include_poly, poly_cumulative = poly_cumulative + poly_fit_iter; end

        fitted_iter = sum(AFP_fit_iter(:,1) .* sin(2*pi*AFP_fit_iter(:,2).*tspan + AFP_fit_iter(:,3)), 1)';
        poly_part_iter = zeros(size(fitted_iter));
        if include_poly, poly_part_iter = polyval(poly_fit_iter, tspan)'; end

        residual_signal = residual_signal - fitted_iter - poly_part_iter;
        [~, AFP_peaks_res] = fft_libration(residual_signal, Fs, num_freq_fit_res, do_detrend_log, min_peak_prominence, min_period_diff);
        AFP_guess = AFP_peaks_res;
    end

    % --- 6. Rifinimento Globale Finale ---
    N_all = size(AFP_cumulative, 1);
    if num_iter_residual > 1
        if isempty(AFP_cumulative) || size(AFP_cumulative, 2) < 3
            AFP_fit = []; AFP_removed = []; poly_fit = poly_cumulative;
            if include_poly, poly_part = polyval(poly_fit, tspan)'; else, poly_part = zeros(length(tspan), 1); end
            s_t_fit = poly_part; s_t_filtered = poly_part; s_t_truncated = poly_part;
            return; 
        end
        initial_params_stage2_final = [AFP_cumulative(:,1); AFP_cumulative(:,2); AFP_cumulative(:,3)];
        if include_poly, initial_params_stage2_final = [initial_params_stage2_final; poly_cumulative(:)]; end
        stage2_params_final = lsqcurvefit(@(p,x) model_stage2(p,x,N_all,include_poly), ...
            initial_params_stage2_final, tspan, s_t, [], [], opts_stage2);
        AFP_cumulative = reshape(stage2_params_final(1:3*N_all), N_all, 3);
        if include_poly, poly_cumulative = stage2_params_final(3*N_all+1:end); else, poly_cumulative = []; end
    end
    poly_fit = poly_cumulative;

    % --- 7. Post-Processing ---
    [~, idx_sort] = sort(abs(AFP_cumulative(:,1)), 'descend');
    AFP_cumulative = AFP_cumulative(idx_sort, :);
    a_fit = AFP_cumulative(:,1); f_fit = AFP_cumulative(:,2); phi_fit = AFP_cumulative(:,3);

    neg_idx = a_fit < 0; a_fit(neg_idx) = -a_fit(neg_idx); phi_fit(neg_idx) = phi_fit(neg_idx) + pi;
    neg_freq_idx = f_fit < 0; f_fit(neg_freq_idx) = -f_fit(neg_freq_idx); phi_fit(neg_freq_idx) = pi - phi_fit(neg_freq_idx);
    phi_fit = wrapTo2Pi(phi_fit);
    AFP_fit = [a_fit, f_fit, phi_fit];

    % --- 8. Ricostruzione Segnali ---
    sinusoid_part = sum(a_fit .* sin(2*pi*f_fit.*tspan + phi_fit), 1)';
    poly_part = zeros(size(sinusoid_part));
    if include_poly, poly_part = polyval(poly_fit, tspan)'; end
    s_t_fit = sinusoid_part + poly_part;

    if num_freq_trunc > 0
        N_trunc = min(num_freq_trunc, N_all);
        sinusoid_part_trunc = sum(a_fit(1:N_trunc) .* sin(2*pi*f_fit(1:N_trunc).*tspan + phi_fit(1:N_trunc)), 1)';
        s_t_truncated = sinusoid_part_trunc + poly_part;
    else
        s_t_truncated = zeros(size(s_t_fit));
    end

    % --- 9. MAPPATURA, FILTRAGGIO E TOOL DI TOLLERANZA PERCENTUALE ---
    if isempty(f_remove)
        s_t_filtered = s_t_fit;
        AFP_removed = []; 
    else
        keep_idx = true(length(f_fit), 1); 
        AFP_removed = zeros(length(f_remove), 3); 
        f_fit_work = f_fit; 
        
        % Vettori di supporto temporanei per stampare la diagnostica corretta
        disc_print = zeros(length(f_remove), 1);
        f_id_print = zeros(length(f_remove), 1);
        amp_print = zeros(length(f_remove), 1);
        status_print = cell(length(f_remove), 1);
        
        for k = 1:length(f_remove)
            f_target = f_remove(k);
            [min_diff, closest_idx] = min(abs(f_fit_work - f_target));
            
            if min_diff < safe_freq_tol
                % Calcola lo scostamento percentuale rispetto alla frequenza teorica
                current_disc = (f_fit_work(closest_idx) - f_target) / f_target * 100;
                f_id_print(k) = f_fit(closest_idx);
                disc_print(k) = current_disc;
                amp_print(k) = a_fit(closest_idx) * 1e6; % Memorizza l'ampiezza per la tabella
                
                % DOPPIO CONTROLLO: Limite di Rayleigh AND Tolleranza Percentuale Fissata
                if abs(current_disc) <= max_disc_pct
                    keep_idx(closest_idx) = false; % OK, RIMOZIONE APPROVATA
                    AFP_removed(k, :) = [a_fit(closest_idx), f_fit(closest_idx), phi_fit(closest_idx)];
                    status_print{k} = '  FOUND';
                    f_fit_work(closest_idx) = Inf; % Blocca accoppiamenti multipli
                else
                    % TRATTATO COME UN FALSO POSITIVO: Troppo lontano in %
                    AFP_removed(k, :) = [0, f_target, 0]; 
                    status_print{k} = 'REJECT'; 
                end
            else
                % Nessun picco nel limite di Rayleigh
                AFP_removed(k, :) = [0, f_target, 0];
                f_id_print(k) = f_target; 
                disc_print(k) = 0;
                amp_print(k) = 0;
                status_print{k} = 'NO PEAK';
            end
        end
        
        % Generazione del segnale filtrato escludendo solo i picchi VALIDATI
        a_k = a_fit(keep_idx); a_k = a_k(:);
        f_k = f_fit(keep_idx); f_k = f_k(:);
        phi_k = phi_fit(keep_idx); phi_k = phi_k(:);
        
        if isempty(a_k)
            filtered_sinusoid = zeros(numel(tspan), 1);
        else
            filtered_sinusoid = sum(a_k .* sin(2*pi*f_k.*tspan(:)' + phi_k), 1)';
        end
        s_t_filtered = filtered_sinusoid + poly_part;

        % --- STAMPA DELLA TABELLA DIAGNOSTICA INTERNA ---
        fprintf('\n  ╠═══════════════════════════════════════════════════════════════════════════════════════╣\n');
        fprintf('  ║  INTERNAL Free Mode Diagnostics (Directly from lsfit_libration_recursive)              ║\n');
        fprintf('  ║  Mode                Amp (µrad)     f_id (h^-1)     f_th (h^-1)   Disc. (%%)   Status ║\n');
        fprintf('  ║  ----------------    ----------  --------------  --------------  ----------  ------- ║\n');
        
        hardcoded_names = {'\nu_{f,\psi} lib', '\nu_{f,\phi} prec', '\nu_{f,\theta} nut', '\nu_{f,w-}', '\nu_{f,w+}'};
        
        for k = 1:length(f_remove)
            if k <= length(hardcoded_names)
                m_name = hardcoded_names{k};
            else
                m_name = sprintf('Mode %d', k);
            end
            if length(m_name) > 16, m_name = m_name(1:16); end 
            
            f_th_h = f_remove(k) / 24;
            f_id_h = f_id_print(k) / 24;
            
            fprintf('  ║  %-16s    %10.4f  %14.8f  %14.8f  %+10.4f  %7s ║\n', ...
                    m_name, amp_print(k), f_id_h, f_th_h, disc_print(k), status_print{k});
        end
        fprintf('  ╚═══════════════════════════════════════════════════════════════════════════════════════╝\n');
    end

    % --- 10. Diagnostica Estesa Globale ---
    if verbose
        T_fit_d = 1./f_fit/24;
        results_table = table(T_fit_d, a_fit, f_fit, phi_fit, ...
            'VariableNames', {'Period_days', 'Amplitude_rad', 'Freq_hr_1', 'Phase_rad'});
        disp('  > Final Fitted Frequency Components:')
        disp(results_table)
    end
end

% --- Funzioni Modello ausiliarie ---
function y = model_stage1(p, t, AFP_fixed, include_poly)
    N = size(AFP_fixed, 1);
    A = p(1:N); phi = p(N+1:2*N);
    y = sum(A .* sin(2*pi*AFP_fixed(:,2).*t + phi), 1);
    if include_poly, y = y + polyval(p(2*N+1:end), t); end
    y = y(:);
end

function y = model_stage2(p, t, Nfreq, include_poly)
    A = p(1:Nfreq); f = p(Nfreq+1:2*Nfreq); phi = p(2*Nfreq+1:3*Nfreq);
    y = sum(A .* sin(2*pi*f.*t + phi), 1);
    if include_poly, y = y + polyval(p(3*Nfreq+1:end), t); end
    y = y(:);
end

%{

function [AFP_fit, s_t_fit, s_t_filtered, poly_fit, s_t_truncated, AFP_removed] = lsfit_libration_recursive(s_t, AFP_guess, tspan, f_remove, verbose, poly_guess, max_iter_lsfit, num_iter_residual, num_freq_trunc)
% LSFIT_LIBRATION_RECURSIVE

    % --- 1. Gestione Ingressi Opzionali e Default ---
    if nargin < 4 || isempty(f_remove), f_remove = []; end
    if nargin < 5, verbose = true; end
    if nargin < 6, poly_guess = []; end 
    if nargin < 7, max_iter_lsfit = 25; end
    if nargin < 8, num_iter_residual = 1; end
    if nargin < 9, num_freq_trunc = 0; end

    include_poly = ~isempty(poly_guess);

    % Impostazioni FFT
    num_freq_fit_res = 6;
    do_detrend_log = false;
    min_peak_prominence = 1e-7;
    min_period_diff = 0.0001;

    s_t = s_t(:);
    tspan = tspan(:)';
    dt = abs(tspan(2) - tspan(1));
    Fs = 1/dt;

    % --- 2. Calcolo Limite di Rayleigh ---
    T_span_total = max(tspan) - min(tspan);
    f_rayleigh = 1 / T_span_total;
    safe_freq_tol = 1.5 * f_rayleigh; 

    if verbose
        fprintf('\n[LSFIT INTERNAL] Fit started. Signal span: %.2f days | Rayleigh limit (df): %e\n', T_span_total, f_rayleigh);
    end

    % --- 3. Iniezione Intelligente Frequenze Libere ---
    if ~isempty(f_remove)
        f_targets = unique(f_remove(:)); 
        seed_amp = 1e-8;                 
        
        for k = 1:length(f_targets)
            f_target = f_targets(k);
            if isempty(AFP_guess)
                min_dist = inf;
            else
                min_dist = min(abs(AFP_guess(:,2) - f_target));
            end
            
            if min_dist >= safe_freq_tol
                AFP_guess = [AFP_guess; seed_amp, f_target, 0];
            end
        end
    end

    % --- 4. Setup LSQCURVEFIT ---
    opts_stage1 = optimoptions('lsqcurvefit', 'Display', 'off', 'TolFun', 1e-12, 'TolX', 1e-30, ...
        'MaxIterations', 5, 'MaxFunctionEvaluations', 5000, 'Algorithm', 'interior-point');
    opts_stage2 = optimoptions('lsqcurvefit', 'Display', 'off', 'TolFun', 1e-12, 'TolX', 1e-30, ...
        'MaxIterations', max_iter_lsfit, 'MaxFunctionEvaluations', 5000, 'Algorithm', 'interior-point');

    AFP_cumulative = []; 
    poly_cumulative = zeros(size(poly_guess(:))); 
    residual_signal = s_t;

    % --- 5. Loop Fit Ricorsivo ---
    for iter = 1:num_iter_residual
        num_freq_fit = size(AFP_guess, 1);
        if num_freq_fit == 0, break; end

        poly_guess_iter = [];
        if include_poly, poly_guess_iter = poly_cumulative; end

        % STAGE 1
        initial_params_stage1 = [AFP_guess(:,1); AFP_guess(:,3)];
        if include_poly, initial_params_stage1 = [initial_params_stage1; poly_guess_iter]; end
        stage1_params = lsqcurvefit(@(p,x) model_stage1(p,x,AFP_guess,include_poly), ...
            initial_params_stage1, tspan, residual_signal, [], [], opts_stage1);
        AP_fit_stage1 = reshape(stage1_params(1:2*num_freq_fit), num_freq_fit, 2);
        
        poly_stage1 = [];
        if include_poly, poly_stage1 = stage1_params(2*num_freq_fit+1:end); end

        % STAGE 2
        initial_params_stage2 = [AP_fit_stage1(:,1); AFP_guess(:,2); AP_fit_stage1(:,2)];
        if include_poly, initial_params_stage2 = [initial_params_stage2; poly_stage1]; end
        stage2_params = lsqcurvefit(@(p,x) model_stage2(p,x,num_freq_fit,include_poly), ...
            initial_params_stage2, tspan, residual_signal, [], [], opts_stage2);

        AFP_fit_iter = reshape(stage2_params(1:3*num_freq_fit), num_freq_fit, 3);
        poly_fit_iter = [];
        if include_poly, poly_fit_iter = stage2_params(3*num_freq_fit+1:end); end

        AFP_cumulative = [AFP_cumulative; AFP_fit_iter];
        if include_poly, poly_cumulative = poly_cumulative + poly_fit_iter; end

        fitted_iter = sum(AFP_fit_iter(:,1) .* sin(2*pi*AFP_fit_iter(:,2).*tspan + AFP_fit_iter(:,3)), 1)';
        poly_part_iter = zeros(size(fitted_iter));
        if include_poly, poly_part_iter = polyval(poly_fit_iter, tspan)'; end

        residual_signal = residual_signal - fitted_iter - poly_part_iter;
        [~, AFP_peaks_res] = fft_libration(residual_signal, Fs, num_freq_fit_res, do_detrend_log, min_peak_prominence, min_period_diff);
        AFP_guess = AFP_peaks_res;
    end

    % --- 6. Rifinimento Globale ---
    N_all = size(AFP_cumulative, 1);
    if num_iter_residual > 1
        if isempty(AFP_cumulative) || size(AFP_cumulative, 2) < 3
            AFP_fit = []; AFP_removed = []; poly_fit = poly_cumulative;
            if include_poly, poly_part = polyval(poly_fit, tspan)'; else, poly_part = zeros(length(tspan), 1); end
            s_t_fit = poly_part; s_t_filtered = poly_part; s_t_truncated = poly_part;
            return; 
        end

        initial_params_stage2_final = [AFP_cumulative(:,1); AFP_cumulative(:,2); AFP_cumulative(:,3)];
        if include_poly, initial_params_stage2_final = [initial_params_stage2_final; poly_cumulative(:)]; end
        stage2_params_final = lsqcurvefit(@(p,x) model_stage2(p,x,N_all,include_poly), ...
            initial_params_stage2_final, tspan, s_t, [], [], opts_stage2);
        AFP_cumulative = reshape(stage2_params_final(1:3*N_all), N_all, 3);
        if include_poly, poly_cumulative = stage2_params_final(3*N_all+1:end); else, poly_cumulative = []; end
    end
    poly_fit = poly_cumulative;

    % --- 7. Condizionamento ---
    [~, idx_sort] = sort(abs(AFP_cumulative(:,1)), 'descend');
    AFP_cumulative = AFP_cumulative(idx_sort, :);
    a_fit = AFP_cumulative(:,1); f_fit = AFP_cumulative(:,2); phi_fit = AFP_cumulative(:,3);

    neg_idx = a_fit < 0;
    a_fit(neg_idx) = -a_fit(neg_idx); phi_fit(neg_idx) = phi_fit(neg_idx) + pi;
    neg_freq_idx = f_fit < 0;
    f_fit(neg_freq_idx) = -f_fit(neg_freq_idx); phi_fit(neg_freq_idx) = pi - phi_fit(neg_freq_idx);

    phi_fit = wrapTo2Pi(phi_fit);
    AFP_fit = [a_fit, f_fit, phi_fit];

    % --- 8. Ricostruzione ---
    sinusoid_part = sum(a_fit .* sin(2*pi*f_fit.*tspan + phi_fit), 1)';
    poly_part = zeros(size(sinusoid_part));
    if include_poly, poly_part = polyval(poly_fit, tspan)'; end
    s_t_fit = sinusoid_part + poly_part;

    if num_freq_trunc > 0
        N_trunc = min(num_freq_trunc, N_all);
        sinusoid_part_trunc = sum(a_fit(1:N_trunc) .* sin(2*pi*f_fit(1:N_trunc).*tspan + phi_fit(1:N_trunc)), 1)';
        s_t_truncated = sinusoid_part_trunc + poly_part;
    else
        s_t_truncated = zeros(size(s_t_fit));
    end

    % --- 9. MAPPATURA E STAMPA DIAGNOSTICA INTERNA ---
    if isempty(f_remove)
        s_t_filtered = s_t_fit;
        AFP_removed = []; 
    else
        keep_idx = true(length(f_fit), 1); 
        AFP_removed = zeros(length(f_remove), 3); 
        f_fit_work = f_fit; 
        
        for k = 1:length(f_remove)
            f_target = f_remove(k);
            [min_diff, closest_idx] = min(abs(f_fit_work - f_target));
            
            if min_diff < safe_freq_tol
                keep_idx(closest_idx) = false;
                AFP_removed(k, :) = [a_fit(closest_idx), f_fit(closest_idx), phi_fit(closest_idx)];
                f_fit_work(closest_idx) = Inf; 
            else
                AFP_removed(k, :) = [0, f_target, 0]; % NO PEAK FALLBACK
            end
        end
        
        a_k = a_fit(keep_idx); a_k = a_k(:);
        f_k = f_fit(keep_idx); f_k = f_k(:);
        phi_k = phi_fit(keep_idx); phi_k = phi_k(:);
        
        if isempty(a_k)
            filtered_sinusoid = zeros(numel(tspan), 1);
        else
            filtered_sinusoid = sum(a_k .* sin(2*pi*f_k.*tspan(:)' + phi_k), 1)';
        end
        s_t_filtered = filtered_sinusoid + poly_part;

        % =========================================================================
        % STAMPA DELLA TABELLA HARDCODED
        % =========================================================================
        %if verbose
            fprintf('\n  ╠═══════════════════════════════════════════════════════════════════════════════════════╣\n');
            fprintf('  ║  INTERNAL Free Mode Diagnostics (Directly from lsfit_libration_recursive)              ║\n');
            fprintf('  ║  Mode                Amp (µrad)     f_id (h^-1)     f_th (h^-1)   Disc. (%%)   Status ║\n');
            fprintf('  ║  ----------------    ----------  --------------  --------------  ----------  ------- ║\n');
            
            % I TUOI NOMI HARDCODED
            hardcoded_names = {'\nu_{f,\psi} lib', '\nu_{f,\phi} prec', '\nu_{f,\theta} nut', '\nu_{f,w-}', '\nu_{f,w+}'};
            
            for k = 1:length(f_remove)
                if k <= length(hardcoded_names)
                    m_name = hardcoded_names{k};
                else
                    m_name = sprintf('Mode %d', k);
                end
                if length(m_name) > 16, m_name = m_name(1:16); end 
                
                amp_urad = AFP_removed(k, 1) * 1e6;
                f_th_h = f_remove(k) / 24;
                f_id_h = AFP_removed(k, 2) / 24;
                
                if amp_urad == 0
                    disc = 0;
                    status = 'NO PEAK';
                else
                    disc = (f_id_h - f_th_h) / f_th_h * 100;
                    status = '  FOUND';
                end
                
                fprintf('  ║  %-16s    %10.4f  %14.8f  %14.8f  %+10.4f  %7s ║\n', m_name, amp_urad, f_id_h, f_th_h, disc, status);
            end
            fprintf('  ╚═══════════════════════════════════════════════════════════════════════════════════════╝\n');
        %end
    end
end

% Helper functions
function y = model_stage1(p, t, AFP_fixed, include_poly)
    N = size(AFP_fixed, 1);
    A = p(1:N); phi = p(N+1:2*N);
    y = sum(A .* sin(2*pi*AFP_fixed(:,2).*t + phi), 1);
    if include_poly, y = y + polyval(p(2*N+1:end), t); end
    y = y(:);
end

function y = model_stage2(p, t, Nfreq, include_poly)
    A = p(1:Nfreq); f = p(Nfreq+1:2*Nfreq); phi = p(2*Nfreq+1:3*Nfreq);
    y = sum(A .* sin(2*pi*f.*t + phi), 1);
    if include_poly, y = y + polyval(p(3*Nfreq+1:end), t); end
    y = y(:);
end

%{
function [AFP_fit, s_t_fit, s_t_filtered, poly_fit, s_t_truncated, AFP_removed] = lsfit_libration_recursive(s_t, AFP_guess, tspan, f_remove, verbose, poly_guess, max_iter_lsfit, num_iter_residual, num_freq_trunc)
% LSFIT_LIBRATION_RECURSIVE Residual fitting variant accumulating polynomial fits
%
% VERSION: Ultra-Robust (Rayleigh-Guarded & Smart Injection & Safe Anti-NaN)
%
% Inputs:
%   s_t               : Input signal vector (residual/observations)
%   AFP_guess         : Initial guess matrix [Amp, Freq, Phase] from FFT
%   tspan             : Time vector corresponding to s_t
%   f_remove          : Frequencies to filter out (free librations)
%   verbose           : Boolean for printing diagnostics
%   poly_guess        : Initial coefficients for polynomial fit (optional)
%   max_iter_lsfit    : Max iterations for lsqcurvefit (Stage 2)
%   num_iter_residual : Number of recursive loops on residuals
%   num_freq_trunc    : Number of top frequencies to keep in truncated output
%
% Outputs:
%   AFP_fit           : Final fitted parameters [Amp, Freq, Phase] sorted by amplitude
%   s_t_fit           : Full reconstructed signal (sinusoids + polynomial)
%   s_t_filtered      : Cleaned signal (sinusoids WITH f_remove REMOVED + polynomial)
%   poly_fit          : Final accumulated polynomial coefficients
%   s_t_truncated     : Truncated signal using only top num_freq_trunc components
%   AFP_removed       : Matrix [Amp, Freq, Phase] of removed modes (strictly mapped to f_remove)

    % --- 1. Gestione Ingressi Opzionali e Default ---
    if nargin < 4 || isempty(f_remove), f_remove = []; end
    if nargin < 5, verbose = true; end
    if nargin < 6, poly_guess = []; end 
    if nargin < 7, max_iter_lsfit = 25; end
    if nargin < 8, num_iter_residual = 1; end
    if nargin < 9, num_freq_trunc = 0; end

    include_poly = ~isempty(poly_guess);

    % Impostazioni FFT interna per i residui
    num_freq_fit_res = 6;
    do_detrend_log = false;
    min_peak_prominence = 1e-7;
    min_period_diff = 0.0001;

    % Forzatura shape vettori (Safety Conversion)
    s_t = s_t(:);
    tspan = tspan(:)';
    dt = abs(tspan(2) - tspan(1));
    Fs = 1/dt;

    % --- 2. Calcolo Tolleranza Fisica (Limite di Rayleigh) ---
    T_span_total = max(tspan) - min(tspan);
    f_rayleigh = 1 / T_span_total;
    safe_freq_tol = 1.5 * f_rayleigh; % Margine di sicurezza del 50% sul limite teorico

    if verbose
        fprintf('\n[LSFIT] Recursive least squares fit started.\n');
        fprintf('  > Signal span: %.2f days | Rayleigh resolution limit (df): %e\n', T_span_total/24, f_rayleigh);
        if include_poly
            fprintf('  > Including polynomial terms of order %d\n', length(poly_guess)-1);
        end
    end

    % --- 3. Iniezione Intelligente delle Frequenze Libere Mancanti ---
    if ~isempty(f_remove)
        f_targets = unique(f_remove(:)); % Evita di iniettare doppietti inutili
        seed_amp = 1e-8;                 % Piccolo "seed" non-nullo per attivare i gradienti
        
        for k = 1:length(f_targets)
            f_target = f_targets(k);
            
            if isempty(AFP_guess)
                min_dist = inf;
            else
                min_dist = min(abs(AFP_guess(:,2) - f_target));
            end
            
            % Inietta solo se il modo libero è fisicamente distinguibile dai picchi FFT esistenti
            if min_dist >= safe_freq_tol
                if verbose
                    fprintf('  > [INJECTION] Adding free freq %e (dist from FFT peak: %e >= Rayleigh tol)\n', f_target, min_dist);
                end
                AFP_guess = [AFP_guess; seed_amp, f_target, 0];
            elseif verbose
                fprintf('  > [SKIP] Free freq %e already captured by FFT or too close to a main peak (dist: %e < %e)\n', f_target, min_dist, safe_freq_tol);
            end
        end
    end

    % --- 4. Setup Opzioni lsqcurvefit ---
    opts_stage1 = optimoptions('lsqcurvefit', 'Display', 'off', 'TolFun', 1e-12, 'TolX', 1e-30, ...
        'MaxIterations', 5, 'MaxFunctionEvaluations', 5000, 'Algorithm', 'interior-point');

    opts_stage2 = optimoptions('lsqcurvefit', 'Display', 'off', 'TolFun', 1e-12, 'TolX', 1e-30, ...
        'MaxIterations', max_iter_lsfit, 'MaxFunctionEvaluations', 5000, 'Algorithm', 'interior-point');

    % Inizializzazione accumulatori globali
    AFP_cumulative = []; 
    poly_cumulative = zeros(size(poly_guess(:))); 
    residual_signal = s_t;

    % --- 5. Loop Principale di Fit Ricorsivo sui Residui ---
    for iter = 1:num_iter_residual
        if verbose, fprintf('  > Iteration %d of residual fitting...\n', iter); end

        num_freq_fit = size(AFP_guess, 1);
        if num_freq_fit == 0
            if verbose, fprintf('    No frequencies to fit in iteration %d, stopping early.\n', iter); end
            break;
        end

        poly_guess_iter = [];
        if include_poly, poly_guess_iter = poly_cumulative; end

        % --- STAGE 1: Fit di Ampiezze e Fasi (Frequenze bloccate) ---
        initial_params_stage1 = [AFP_guess(:,1); AFP_guess(:,3)];
        if include_poly, initial_params_stage1 = [initial_params_stage1; poly_guess_iter]; end

        stage1_params = lsqcurvefit(@(p,x) model_stage1(p,x,AFP_guess,include_poly), ...
            initial_params_stage1, tspan, residual_signal, [], [], opts_stage1);

        AP_fit_stage1 = reshape(stage1_params(1:2*num_freq_fit), num_freq_fit, 2);
        
        poly_stage1 = [];
        if include_poly, poly_stage1 = stage1_params(2*num_freq_fit+1:end); end

        % --- STAGE 2: Fit non-lineare globale (Ampiezze, Frequenze e Fasi libere) ---
        initial_params_stage2 = [AP_fit_stage1(:,1); AFP_guess(:,2); AP_fit_stage1(:,2)];
        if include_poly, initial_params_stage2 = [initial_params_stage2; poly_stage1]; end

        stage2_params = lsqcurvefit(@(p,x) model_stage2(p,x,num_freq_fit,include_poly), ...
            initial_params_stage2, tspan, residual_signal, [], [], opts_stage2);

        % Estrazione risultati iterazione
        AFP_fit_iter = reshape(stage2_params(1:3*num_freq_fit), num_freq_fit, 3);
        
        poly_fit_iter = [];
        if include_poly, poly_fit_iter = stage2_params(3*num_freq_fit+1:end); end

        % Accumulo dei risultati
        AFP_cumulative = [AFP_cumulative; AFP_fit_iter];
        if include_poly, poly_cumulative = poly_cumulative + poly_fit_iter; end

        % Calcolo del segnale fittato in questa iterazione per aggiornare il residuo
        fitted_iter = sum(AFP_fit_iter(:,1) .* sin(2*pi*AFP_fit_iter(:,2).*tspan + AFP_fit_iter(:,3)), 1)';
        poly_part_iter = zeros(size(fitted_iter));
        if include_poly, poly_part_iter = polyval(poly_fit_iter, tspan)'; end

        residual_signal = residual_signal - fitted_iter - poly_part_iter;

        % Cerca nuovi picchi sul residuo per la prossima iterazione
        [~, AFP_peaks_res] = fft_libration(residual_signal, Fs, num_freq_fit_res, do_detrend_log, min_peak_prominence, min_period_diff);
        AFP_guess = AFP_peaks_res;
    end

    % --- 6. Rifinimento Globale Finale (Se num_iter_residual > 1) ---
    N_all = size(AFP_cumulative, 1);

    if num_iter_residual > 1
        if verbose, fprintf('  > Final global refinement of all %d frequencies...\n', N_all); end

        if isempty(AFP_cumulative) || size(AFP_cumulative, 2) < 3
            fprintf('    [Warning] Skipping final refinement: No valid frequencies found.\n');
            AFP_fit = []; AFP_removed = []; poly_fit = poly_cumulative;
            if include_poly, poly_part = polyval(poly_fit, tspan)'; else, poly_part = zeros(length(tspan), 1); end
            s_t_fit = poly_part; s_t_filtered = poly_part; s_t_truncated = poly_part;
            return; 
        end

        initial_params_stage2_final = [AFP_cumulative(:,1); AFP_cumulative(:,2); AFP_cumulative(:,3)];
        if include_poly, initial_params_stage2_final = [initial_params_stage2_final; poly_cumulative(:)]; end

        stage2_params_final = lsqcurvefit(@(p,x) model_stage2(p,x,N_all,include_poly), ...
            initial_params_stage2_final, tspan, s_t, [], [], opts_stage2);

        AFP_cumulative = reshape(stage2_params_final(1:3*N_all), N_all, 3);
        if include_poly, poly_cumulative = stage2_params_final(3*N_all+1:end); else, poly_cumulative = []; end
    end

    poly_fit = poly_cumulative;

    % --- 7. Post-Processing: Condizionamento Matematico Standardizzato ---
    [~, idx_sort] = sort(abs(AFP_cumulative(:,1)), 'descend');
    AFP_cumulative = AFP_cumulative(idx_sort, :);

    a_fit = AFP_cumulative(:,1);
    f_fit = AFP_cumulative(:,2);
    phi_fit = AFP_cumulative(:,3);

    % Forza ampiezze positive
    neg_idx = a_fit < 0;
    a_fit(neg_idx) = -a_fit(neg_idx);
    phi_fit(neg_idx) = phi_fit(neg_idx) + pi;

    % Forza frequenze positive
    neg_freq_idx = f_fit < 0;
    f_fit(neg_freq_idx) = -f_fit(neg_freq_idx);
    phi_fit(neg_freq_idx) = pi - phi_fit(neg_freq_idx);

    % Normalizza le fasi nell'intervallo [0, 2pi]
    phi_fit = wrapTo2Pi(phi_fit);
    AFP_fit = [a_fit, f_fit, phi_fit];

    % --- 8. Ricostruzione Segnali Temporali ---
    sinusoid_part = sum(a_fit .* sin(2*pi*f_fit.*tspan + phi_fit), 1)';
    poly_part = zeros(size(sinusoid_part));
    if include_poly, poly_part = polyval(poly_fit, tspan)'; end

    s_t_fit = sinusoid_part + poly_part;

    % Ricostruzione Troncata (Se richiesta)
    if num_freq_trunc > 0
        N_trunc = min(num_freq_trunc, N_all);
        sinusoid_part_trunc = sum(a_fit(1:N_trunc) .* sin(2*pi*f_fit(1:N_trunc).*tspan + phi_fit(1:N_trunc)), 1)';
        s_t_truncated = sinusoid_part_trunc + poly_part;
    else
        s_t_truncated = zeros(size(s_t_fit));
    end

    % --- 9. Filtraggio Frequenze e Mappatura Rigorosa Ordinata Anti-Crash ---
    if isempty(f_remove)
        s_t_filtered = s_t_fit;
        AFP_removed = []; 
    else
        keep_idx = true(length(f_fit), 1); 
        AFP_removed = zeros(length(f_remove), 3); % Struttura ad allocazione fissa ordinata come f_remove
        f_fit_work = f_fit;                       % Copia di lavoro per bloccare assegnazioni multiple (anti-doppietto)
        
        for k = 1:length(f_remove)
            f_target = f_remove(k);
            
            [min_diff, closest_idx] = min(abs(f_fit_work - f_target));
            
            % Controllo di ammissibilità basato sul limite di Rayleigh
            if min_diff < safe_freq_tol
                keep_idx(closest_idx) = false;
                AFP_removed(k, :) = [a_fit(closest_idx), f_fit(closest_idx), phi_fit(closest_idx)];
                f_fit_work(closest_idx) = Inf; % Spegne la frequenza fittata per evitare doppi accoppiamenti
            else
                % [SAFE FALLBACK ANTI-NAN]: Modo non trovato. Ampiezza=0, Freq=Teorica, Fase=0.
                AFP_removed(k, :) = [0, f_target, 0]; 
            end
        end
        
        % Ricostruisci il segnale filtrato eliminando i modi liberi identificati
        a_k = a_fit(keep_idx); a_k = a_k(:);
        f_k = f_fit(keep_idx); f_k = f_k(:);
        phi_k = phi_fit(keep_idx); phi_k = phi_k(:);
        
        if isempty(a_k)
            filtered_sinusoid = zeros(numel(tspan), 1);
        else
            filtered_sinusoid = sum(a_k .* sin(2*pi*f_k.*tspan(:)' + phi_k), 1)';
        end
        
        s_t_filtered = filtered_sinusoid + poly_part;
    end

    % --- 10. Stampa Diagnostica dei Risultati ---
    if verbose
        T_fit_d = 1./f_fit/24;
        results_table = table(T_fit_d, a_fit, f_fit, phi_fit, ...
            'VariableNames', {'Period_days', 'Amplitude_rad', 'Freq_hr_1', 'Phase_rad'});
        disp('  > Final Fitted Frequency Components:')
        disp(results_table)
        
        if include_poly
            formatSpec = '  > Accumulated Polynomial coeffs [a_n, ..., a_0] = [';
            formatSpec = [formatSpec, repmat('%e ', 1, length(poly_fit)), ']\n\n'];
            fprintf(formatSpec, poly_fit);
        end
    end
end

% =========================================================================
% HELPER MODEL FUNCTIONS (Eseguite internamente da lsqcurvefit)
% =========================================================================
function y = model_stage1(p, t, AFP_fixed, include_poly)
    N = size(AFP_fixed, 1);
    A = p(1:N);
    phi = p(N+1:2*N);
    y = sum(A .* sin(2*pi*AFP_fixed(:,2).*t + phi), 1);
    if include_poly
        poly_coeffs = p(2*N+1:end);
        y = y + polyval(poly_coeffs, t);
    end
    y = y(:);
end

function y = model_stage2(p, t, Nfreq, include_poly)
    A = p(1:Nfreq);
    f = p(Nfreq+1:2*Nfreq);
    phi = p(2*Nfreq+1:3*Nfreq);
    y = sum(A .* sin(2*pi*f.*t + phi), 1);
    if include_poly
        poly_coeffs = p(3*Nfreq+1:end);
        y = y + polyval(poly_coeffs, t);
    end
    y = y(:);
end

%{
function [AFP_fit, s_t_fit, s_t_filtered, poly_fit, s_t_truncated, AFP_removed] = lsfit_libration_recursive(s_t, AFP_guess, tspan, f_remove, verbose, poly_guess, max_iter_lsfit, num_iter_residual, num_freq_trunc)
% LSFIT_LIBRATION_RECURSIVE Residual fitting variant accumulating polynomial fits
%
% Inputs/outputs same as original, with the addition of AFP_removed.
% AFP_removed: An N x 3 matrix [Amplitude, Frequency, Phase] of the components
%              that were removed by the filter (f_remove).
%
% This version recursively fits residuals, accumulates polynomials by summing,
% and returns combined sinusoids + sum(polynomials).
% Final global refinement is commented out.

% Handle optional inputs
if nargin < 4 || isempty(f_remove), f_remove = []; end
if nargin < 5, verbose = true; end
if nargin < 6, poly_guess = []; end 
if nargin < 7, max_iter_lsfit = 25; end
if nargin < 8, num_iter_residual = 1; end
if nargin < 9, num_freq_trunc = 0; end

% Fit polynomial if initial guess is provided
include_poly = ~isempty(poly_guess);

% Settings for internal call to fft
num_freq_fit_res = 6;
do_detrend_log = false;
min_peak_prominence = 1e-7;
min_period_diff = 0.0001;

% Set dt
dt = abs(tspan(2) - tspan(1));
Fs = 1/dt;

% Safety conversion row-col
s_t = s_t(:);
tspan = tspan(:)';



if verbose
    fprintf('Recursive least squares fit of libration amplitudes started\n');
    if include_poly
        fprintf('Including polynomial terms of order %d\n', length(poly_guess)-1);
    end
end

opts_stage1 = optimoptions('lsqcurvefit', ...
    'Display', 'off', ...
    'TolFun', 1e-12, ...
    'TolX', 1e-30, ...
    'MaxIterations', 5, ...
    'MaxFunctionEvaluations', 5000, ...
    'Algorithm', 'interior-point');

opts_stage2 = optimoptions('lsqcurvefit', ...
    'Display', 'off', ...
    'TolFun', 1e-12, ...
    'TolX', 1e-30, ...
    'MaxIterations', max_iter_lsfit, ...
    'MaxFunctionEvaluations', 5000, ...
    'Algorithm', 'interior-point');

% Initialize cumulative outputs
AFP_cumulative = []; % all sinusoids combined
poly_cumulative = zeros(size(poly_guess(:))); % sum of polynomial coeffs

residual_signal = s_t;

for iter = 1:num_iter_residual

    if verbose
        fprintf('\nIteration %d of residual fitting...\n', iter);
    end

    num_freq_fit = size(AFP_guess,1);

    if num_freq_fit == 0
        if verbose
            fprintf('No frequencies to fit in iteration %d, stopping early.\n', iter);
        end
        break;
    end

    % Prepare current polynomial initial guess
    if include_poly
        poly_guess_iter = poly_cumulative;
    else
        poly_guess_iter = [];
    end

    % Stage 1: Fit amplitudes and phases (frequencies fixed)
    initial_params_stage1 = [AFP_guess(:,1); AFP_guess(:,3)];
    if include_poly
        initial_params_stage1 = [initial_params_stage1; poly_guess_iter];
    end

    if verbose
        fprintf('Stage 1: Fit amplitudes and phases on residual\n');
    end

    stage1_params = lsqcurvefit(@(p,x) model_stage1(p,x,AFP_guess,include_poly), ...
        initial_params_stage1, ...
        tspan, residual_signal, [], [], opts_stage1);

    AP_fit_stage1 = reshape(stage1_params(1:2*num_freq_fit), num_freq_fit, 2);

    if include_poly
        poly_stage1 = stage1_params(2*num_freq_fit+1:end);
    else
        poly_stage1 = [];
    end

    % Stage 2: Fit amplitudes, frequencies, and phases
    initial_params_stage2 = [AP_fit_stage1(:,1); AFP_guess(:,2); AP_fit_stage1(:,2)];
    if include_poly
        initial_params_stage2 = [initial_params_stage2; poly_stage1];
    end

    if verbose
        fprintf('Stage 2: Fit amplitudes, frequencies, and phases on residual\n');
    end

    stage2_params = lsqcurvefit(@(p,x) model_stage2(p,x,num_freq_fit,include_poly), ...
        initial_params_stage2, ...
        tspan, residual_signal, [], [], opts_stage2);

    AFP_fit_iter = reshape(stage2_params(1:3*num_freq_fit), num_freq_fit, 3);

    if include_poly
        poly_fit_iter = stage2_params(3*num_freq_fit+1:end);
    else
        poly_fit_iter = [];
    end

    % Accumulate sinusoids
    AFP_cumulative = [AFP_cumulative; AFP_fit_iter];

    % Accumulate polynomials by summation
    if include_poly
        % Sum polynomial coefficients element-wise
        poly_cumulative = poly_cumulative + poly_fit_iter;
    end

    % Compute fitted signal for this iteration (sinusoids + polynomial)
    fitted_iter = sum(AFP_fit_iter(:,1) .* sin(2*pi*AFP_fit_iter(:,2).*tspan + AFP_fit_iter(:,3)),1)';
    poly_part_iter = zeros(size(fitted_iter));
    if include_poly
        poly_part_iter = polyval(poly_fit_iter, tspan)';
    end

    % Update residual by removing fitted sinusoid + polynomial components
    residual_signal = residual_signal - fitted_iter - poly_part_iter;

    % Find new peaks in residual for next iteration

    [~, AFP_peaks_res] = fft_libration(residual_signal, Fs, num_freq_fit_res, do_detrend_log, min_peak_prominence, min_period_diff);

    AFP_guess = AFP_peaks_res;

end



% Final global refinement commented out:
N_all = size(AFP_cumulative,1);

if num_iter_residual > 1

    if verbose
        fprintf('\nFinal global refinement of all frequencies...\n');
    end


    % ADD THIS SAFETY CHECK:
    if isempty(AFP_cumulative) || size(AFP_cumulative, 2) < 3
        fprintf('  > Skipping final refinement: No valid frequencies found.\n');
        
        % 1. Set frequency array to empty
        AFP_fit = [];
        AFP_removed = []; % Added to prevent output errors
        
        % 2. Assign the accumulated polynomial fit
        poly_fit = poly_cumulative;
        
        % 3. Calculate the polynomial signal (or zeros if no poly)
        if include_poly
            poly_part = polyval(poly_fit, tspan)';
        else
            poly_part = zeros(length(tspan), 1);
        end
        
        % 4. Assign the signal to all required output variables
        s_t_fit = poly_part;
        s_t_filtered = poly_part;
        s_t_truncated = poly_part;
        
        return; % Safe to exit early now!
    end

    initial_params_stage2_final = [AFP_cumulative(:,1); AFP_cumulative(:,2); AFP_cumulative(:,3)];
    if include_poly
        initial_params_stage2_final = [initial_params_stage2_final; poly_cumulative(:)];
    end

    stage2_params_final = lsqcurvefit(@(p,x) model_stage2(p,x,N_all,include_poly), ...
        initial_params_stage2_final, ...
        tspan, s_t, [], [], opts_stage2);

    AFP_cumulative = reshape(stage2_params_final(1:3*N_all), N_all, 3);
    if include_poly
        poly_cumulative = stage2_params_final(3*N_all+1:end);
    else
        poly_cumulative = [];
    end

end


% Prepare output polynomial coefficients as sum of all fits
poly_fit = poly_cumulative;

% Process amplitudes and phases for cumulative AFP

% Sort each parameter's rows by amplitude (1st column) in descending order
[~, idx_sort] = sort(abs(AFP_cumulative(:,1)), 'descend');
AFP_cumulative = AFP_cumulative(idx_sort, :);


a_fit = AFP_cumulative(:,1);
f_fit = AFP_cumulative(:,2);
phi_fit = AFP_cumulative(:,3);

% Ensure positive amplitudes
neg_idx = a_fit < 0;
a_fit(neg_idx) = -a_fit(neg_idx);
phi_fit(neg_idx) = phi_fit(neg_idx) + pi;

% Ensure positive frequencies
neg_freq_idx = f_fit < 0;
f_fit(neg_freq_idx) = -f_fit(neg_freq_idx);
phi_fit(neg_freq_idx) = pi - phi_fit(neg_freq_idx);

% Wrap phases
phi_fit = wrapTo2Pi(phi_fit);

AFP_fit = [a_fit, f_fit, phi_fit];

% Build final reconstructed signal (sinusoids + polynomial)
sinusoid_part = sum(a_fit .* sin(2*pi*f_fit.*tspan + phi_fit),1)';
poly_part = zeros(size(sinusoid_part));
if include_poly
    poly_part = polyval(poly_fit, tspan)';
end

s_t_fit = sinusoid_part + poly_part;


if num_freq_trunc > 0
    N_trunc = min(num_freq_trunc, N_all);
    % Build final reconstructed signal (sinusoids + polynomial) truncated
    sinusoid_part_trunc = sum(a_fit(1:N_trunc,:) .* sin(2*pi*f_fit(1:N_trunc,:).*tspan + phi_fit(1:N_trunc,:)),1)';
    poly_part = zeros(size(sinusoid_part_trunc)); %?? 1?
    if include_poly
        poly_part = polyval(poly_fit, tspan)';
    end

    s_t_truncated = sinusoid_part_trunc + poly_part;
else
    s_t_truncated = 0*s_t_fit;
end


%% Handle frequency filtering
% Fixed bug here: changed `num_freq_fit` to `length(f_fit)`
if isempty(f_remove)
    s_t_filtered = s_t_fit;
    AFP_removed = []; % Initialize empty if nothing to remove
else
    keep_idx = true(length(f_fit), 1); 
    tol_f = 1e-4;
    
    for f = f_remove(:)'
        [~, closest_idx] = min(abs(f_fit - f));
        if abs(f_fit(closest_idx) - f) < tol_f
            keep_idx(closest_idx) = false;
        end
    end
    
    % Store the exact [Amplitude, Frequency, Phase] of the removed components
    AFP_removed = [a_fit(~keep_idx), f_fit(~keep_idx), phi_fit(~keep_idx)];
    
    filtered_sinusoid = sum(a_fit(keep_idx) .* sin(2*pi*f_fit(keep_idx).*tspan + phi_fit(keep_idx)), 1)';
    s_t_filtered = filtered_sinusoid + poly_part;
end

% Display results
if verbose
    T_fit_d = 1./f_fit/24;
    results_table = table(T_fit_d, a_fit, f_fit, phi_fit, ...
        'VariableNames', {'Period [days]', 'Amplitude [rad]', 'Freq [day^-1]', 'Phase [rad]'});
    disp('Fitted frequency components:')
    disp(results_table)
    
    if include_poly
        formatSpec = ['\n %% Polynomial coefficients [a_n, ..., a_0] = [', repmat('%e ', 1, length(poly_fit)), ']\n'];
        fprintf(formatSpec, poly_fit);
    end
end

end

%% Helper model functions
function y = model_stage1(p, t, AFP_fixed, include_poly)
N = size(AFP_fixed,1);
A = p(1:N);
phi = p(N+1:2*N);
y = sum(A .* sin(2*pi*AFP_fixed(:,2).*t + phi),1);
if include_poly
    poly_coeffs = p(2*N+1:end);
    y = y + polyval(poly_coeffs, t);
end
y = y(:);
end

function y = model_stage2(p, t, Nfreq, include_poly)
A = p(1:Nfreq);
f = p(Nfreq+1:2*Nfreq);
phi = p(2*Nfreq+1:3*Nfreq);
y = sum(A .* sin(2*pi*f.*t + phi),1);
if include_poly
    poly_coeffs = p(3*Nfreq+1:end);
    y = y + polyval(poly_coeffs, t);
end
y = y(:);
end


%}

%}


%}

%}