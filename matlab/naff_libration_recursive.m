function [AFP_fit, s_t_fit, s_t_filtered, poly_fit, s_t_truncated] = naff_libration_recursive(s_t, AFP_guess, tspan, f_remove, verbose, poly_guess, max_iter_lsfit, num_iter_residual, num_freq_trunc, nfreq_per_iter, use_hilbert)
% LSFIT_LIBRATION_RECURSIVE_NAFF
% Sostituisce il fitting ai minimi quadrati/FFT con l'algoritmo NAFF.
% Mantiene la stessa struttura di I/O per un'integrazione immediata.

    % Handle optional inputs
    if nargin < 4 || isempty(f_remove), f_remove = []; end
    if nargin < 5, verbose = true; end
    if nargin < 6, poly_guess = []; end 
    if nargin < 7, max_iter_lsfit = 25; end % Ignorato da NAFF, mantenuto per compatibilità
    if nargin < 8, num_iter_residual = 1; end
    if nargin < 9, num_freq_trunc = 0; end
    if nargin < 10, nfreq_per_iter = 6; end
    if nargin < 11, use_hilbert = true; end

    % Setup Time Vector
    s_t = s_t(:);
    tspan = tspan(:)';
    dt = abs(tspan(2) - tspan(1));
    t_epoch = tspan(1); % Crucial for phase correction
    N_total = length(s_t);

    if verbose
        fprintf('--- NAFF Recursive Fit of Libration Amplitudes ---\n');
    end

    %% 1. Polynomial Detrending
    include_poly = ~isempty(poly_guess);
    if include_poly
        poly_order = length(poly_guess) - 1;
        if verbose
            fprintf('Detrending polinomiale iniziale di ordine %d...\n', poly_order);
        end
        % Fit the polynomial once on the raw data
        poly_fit = polyfit(tspan, s_t', poly_order);
        poly_part = polyval(poly_fit, tspan)';
        y_signal = s_t - poly_part;
    else
        poly_fit = [];
        poly_part = zeros(N_total, 1);
        y_signal = s_t;
    end

    %% 2. Preparazione Segnale Complesso e Troncamento NAFF-Compatibile
    % Usiamo la trasformata di Hilbert per creare il segnale analitico (parte complessa)
    % Questo aiuta NAFF a cercare solo frequenze fisiche positive
    

    %{
    % Trova la lunghezza NT massima che soddisfa i vincoli di NAFF
    % (Appena sopra o uguale a 2^pow, e multiplo di 6)
    pow = floor(log2(N_total));
    base_NT = 2^pow;
    NT = base_NT;
    while mod(NT, 6) ~= 0
        NT = NT + 1;
    end
    
    % Se per caso supera il tspan, scendiamo alla potenza precedente
    if NT > N_total
        pow = pow - 1;
        NT = 2^pow;
        while mod(NT, 6) ~= 0
            NT = NT + 1;
        end
    end

    if verbose
        fprintf('Lunghezza originale: %d campioni. Blocco compatibile NAFF estratto: %d campioni.\n', N_total, NT);
    end
    %}
    NT = N_total;
    
    t_samples_naff = (0:NT-1)';
    dt = tspan(2)-tspan(1);
    

    if use_hilbert
        % Hilbert transform
        z_signal = hilbert(y_signal);
        y_naff   = real(z_signal(1:NT));
        yp_naff  = imag(z_signal(1:NT));
    else
        % Use the real signal
        y_naff  = y_signal(1:NT);
        yp_naff = 0 * y_naff;
    end

    %% 3. Ciclo NAFF Iterativo
    WindowType = 0; % 1 = Hanning (consigliato se non ci sono macro-trend ultra-lunghi)
    
    % Quante frequenze estrarre per iterazione? 
    % Se fornito dal guess, usa quello, altrimenti un default di 6.
    % if ~isempty(AFP_guess)
    %     nfreq_per_iter = size(AFP_guess, 1);
    % else
    %     nfreq_per_iter = 6; 
    % end



    AFP_cumulative = [];

    for iter = 1:num_iter_residual

        if iter ==1
            WindowType = 0;
        elseif iter >= 2
            WindowType = 1;
        end
        

        if verbose
            fprintf('  Passo NAFF %d/%d (Estrazione di %d frequenze)...\n', iter, num_iter_residual, nfreq_per_iter);
        end

        [nu_raw, ampl_raw, phase_raw] = calcnaff(y_naff, yp_naff, WindowType, nfreq_per_iter);

        % Converti da pulsazione adimensionale (nu) a frequenza in tempo fisico (f)
        % e salva.
        f_raw = nu_raw / (2 * pi * dt);

        % Accumula i risultati raw temporaneamente
        % Nota: Le fasi raw di NAFF sono relative a t=0 (indice 0 dell'array troncato).
        batch_results = [ampl_raw, f_raw, phase_raw];
        AFP_cumulative = [AFP_cumulative; batch_results];

        % Ricostruisci il batch sul dominio ristretto e sottrailo
        z_batch = zeros(NT, 1);
        for k = 1:length(nu_raw)
            z_batch = z_batch + ampl_raw(k) * exp(1i * (nu_raw(k) * t_samples_naff + phase_raw(k)));
        end

        y_naff = y_naff - real(z_batch);
        yp_naff = yp_naff - imag(z_batch);
    end

    %% 4. Formattazione e Correzione Fase per Output Finale
    if isempty(AFP_cumulative)
        AFP_fit = [];
        s_t_fit = poly_part;
        s_t_filtered = poly_part;
        s_t_truncated = poly_part;
        return;
    end

    % Ordinamento per ampiezza discendente
    [~, idx_sort] = sort(abs(AFP_cumulative(:,1)), 'descend');
    AFP_cumulative = AFP_cumulative(idx_sort, :);

    a_fit = AFP_cumulative(:,1);
    f_fit = AFP_cumulative(:,2);
    phi_naff = AFP_cumulative(:,3);

    % ATTENZIONE: CORREZIONE FASE
    % NAFF modella la parte reale come: A * cos(2*pi*f*(t - t_epoch) + phi_naff)
    % Il tuo codice originale usa:      A * sin(2*pi*f*t + phi_user)
    % Per renderli uguali, eguagliamo gli argomenti e usiamo cos(x) = sin(x + pi/2)
    % Quindi: phi_user = phi_naff - 2*pi*f*t_epoch + pi/2
    phi_fit = phi_naff - (2 * pi * f_fit * t_epoch) + (pi / 2);

    % Cleanup dei segni e wrapping
    neg_idx = a_fit < 0;
    a_fit(neg_idx) = -a_fit(neg_idx);
    phi_fit(neg_idx) = phi_fit(neg_idx) + pi;

    neg_freq_idx = f_fit < 0;
    f_fit(neg_freq_idx) = -f_fit(neg_freq_idx);
    phi_fit(neg_freq_idx) = pi - phi_fit(neg_freq_idx);

    phi_fit = wrapTo2Pi(phi_fit);

    % Matrice Risultati Finiti
    AFP_fit = [a_fit, f_fit, phi_fit];
    N_all = size(AFP_fit, 1);

    %% 5. Ricostruzione Totale sul Tspan Integrale
    sinusoid_part = sum(a_fit .* sin(2*pi*f_fit.*tspan + phi_fit), 1)';
    s_t_fit = sinusoid_part + poly_part;

    %% 6. Troncamento (s_t_truncated)
    if num_freq_trunc > 0
        N_trunc = min(num_freq_trunc, N_all);
        sinusoid_part_trunc = sum(a_fit(1:N_trunc) .* sin(2*pi*f_fit(1:N_trunc).*tspan + phi_fit(1:N_trunc)), 1)';
        s_t_truncated = sinusoid_part_trunc + poly_part;
    else
        s_t_truncated = zeros(size(s_t_fit));
    end

    %% 7. Filtraggio Frequenze (s_t_filtered)
    if isempty(f_remove)
        s_t_filtered = s_t_fit;
    else
        keep_idx = true(N_all, 1);
        tol_f = 1e-4;
        removed_frequencies = [];
        
        for f = f_remove(:)'
            [~, closest_idx] = min(abs(f_fit - f));
            if abs(f_fit(closest_idx) - f) < tol_f
                keep_idx(closest_idx) = false;
                removed_frequencies = [removed_frequencies, f_fit(closest_idx)];
            end
        end
        
        filtered_sinusoid = sum(a_fit(keep_idx) .* sin(2*pi*f_fit(keep_idx).*tspan + phi_fit(keep_idx)), 1)';
        s_t_filtered = filtered_sinusoid + poly_part;
    end

    %% 8. Stampa a schermo
    if verbose
        T_fit_d = 1 ./ f_fit; % Assumendo che tspan sia già in giorni
        results_table = table(T_fit_d, a_fit, f_fit, phi_fit, ...
            'VariableNames', {'Period', 'Amplitude [rad]', 'Freq', 'Phase [rad]'});
        disp('Componenti di frequenza calcolate con NAFF:')
        disp(results_table)
        
        if include_poly
            formatSpec = ['\n %% Polynomial coefficients [a_n, ..., a_0] = [', repmat('%e ', 1, length(poly_fit)), ']\n'];
            fprintf(formatSpec, poly_fit);
        end
    end
end