function table_LaTeX_AFP_lib(AFP_rho, AFP_iota_sigma, AFP_tau, poly_fit_rho, poly_fit_iota_sigma, poly_fit_tau, satellite_str, num_freq_trunc, print_identified_freqs, tolerance_pct, max_period_tu)
% TABLE_LATEX_AFP_LIB  Print the LaTeX libration tables with frequency identification.
%
% Drop-in replacement for the previous version. Same signature, three changes:
%
%   (1) SIGN FIX in the fundamental frequencies, now matching the SIGNED
%       values of Lainey et al. (2006), Table 2: the pericentric proper modes
%       varpi_1..varpi_4 are PROGRADE (positive) and the nodal proper modes
%       Omega_1..Omega_4 are RETROGRADE (negative). The old code flipped
%       varpi_1..4 and Omega_4, which was doubly inconsistent with the cited
%       source; with the corrected signs the regenerated labels reproduce
%       Lainey's own identifications (nu+varpi_2 at 462.5 d, nu+varpi_3 at
%       482.1 d, nu+varpi_4 at 485.6 d, 2nu+2Omega_2 at 254.6 d, ...).
%
%   (2) TOLERANCE: matching now uses an ABSOLUTE frequency tolerance tied to
%       the Rayleigh resolution of the time span (N_RAYLEIGH / T_SPAN_DAYS),
%       instead of a fixed relative tolerance on the period. A fixed 0.1% of
%       the period is ~50x coarser than the actual resolution in the diurnal
%       band (it cannot separate L_3, L_3+varpi_3, L_3+Omega_3, ...) and
%       arbitrarily strict at long periods. The legacy tolerance_pct argument
%       is accepted but IGNORED (a notice is printed).
%
%   (3) RANKING: among candidates within tolerance, the simplest combination
%       wins: fewest arguments, then smallest sum of |coefficients|, then
%       smallest frequency error. (Same rule as your latest version.)
%
% The caption automatically includes the micro-radian -> metre conversion for
% the satellite, so regenerating the tables does not lose that sentence.

    % ------------------------- tuning constants -------------------------
    T_SPAN_DAYS = 600 * 365.25;   % ephemeris span used in the fits
    N_RAYLEIGH  = 2;              % 1 = formal Rayleigh limit; 2 is safer
    % --------------------------------------------------------------------

    if nargin < 8  || isempty(num_freq_trunc),        num_freq_trunc = 25;          end
    if nargin < 9  || isempty(print_identified_freqs), print_identified_freqs = false; end
    if nargin < 10 || isempty(tolerance_pct),          tolerance_pct = [];           end
    if nargin < 11 || isempty(max_period_tu),          max_period_tu = Inf;          end

    df_tol = N_RAYLEIGH / T_SPAN_DAYS;   % cycles/day
    fprintf('%% Identification: absolute frequency tolerance = %g cycles/day (N_Rayleigh = %d over %.0f days).\n', df_tol, N_RAYLEIGH, T_SPAN_DAYS);
    if ~isempty(tolerance_pct)
        fprintf('%% NOTE: legacy tolerance_pct argument (%g%%) is ignored; Rayleigh criterion used instead.\n', tolerance_pct);
    end
    if max_period_tu < Inf
        fprintf('%% Filtering out periods longer than: %.1f days\n', max_period_tu);
    end

    % ------------------- filter over-long fitted periods -----------------
    if max_period_tu < Inf
        AFP_rho        = AFP_rho(       abs(1./AFP_rho(:,2))        <= max_period_tu, :);
        AFP_iota_sigma = AFP_iota_sigma(abs(1./AFP_iota_sigma(:,2)) <= max_period_tu, :);
        AFP_tau        = AFP_tau(       abs(1./AFP_tau(:,2))        <= max_period_tu, :);
    end

    % ----------------------- reference combinations ----------------------
    if print_identified_freqs
        ref_freq_table = generate_combination_frequencies();
        fprintf('%% Reference table: %d integer combinations of the 16 fundamental arguments.\n', height(ref_freq_table));
    else
        ref_freq_table = table();
    end

    % ------------------------ sort by amplitude --------------------------
    [~, i1] = sort(AFP_rho(:,1),        'descend'); AFP_rho        = AFP_rho(i1,:);
    [~, i2] = sort(AFP_iota_sigma(:,1), 'descend'); AFP_iota_sigma = AFP_iota_sigma(i2,:);
    [~, i3] = sort(AFP_tau(:,1),        'descend'); AFP_tau        = AFP_tau(i3,:);

    num_rows = min([num_freq_trunc, size(AFP_rho,1), size(AFP_iota_sigma,1), size(AFP_tau,1)]);
    scale_fact_amplitude = 1e6;   % rad -> micro-rad

    % ------------------- satellite-dependent conversion ------------------
    radii_km = containers.Map({'io','europa','ganymede','callisto'}, ...
                              [1821.6, 1565.0, 2631.2, 2410.3]);
    sat_lc = lower(satellite_str);
    if isKey(radii_km, sat_lc)
        conv_str = sprintf(' For reference, \\\\SI{1}{\\\\micro\\\\radian} corresponds to \\\\SI{%.2f}{m} on the surface of %s, and to \\\\SI{0.206}{\\\\arcsecond}.', ...
                           radii_km(sat_lc)*1e-3, [upper(satellite_str(1)) satellite_str(2:end)]);
    else
        conv_str = '';
    end

    % --------------------------- LaTeX output ----------------------------
    fprintf('\n');
    fprintf('\\begin{sidewaystable*}[h!]\n');
    fprintf('\\centering\n');
    fprintf(['\\caption{Amplitudes $s_j$, periods $T_j$ and phases $\\phi_j$ of the main %d sine terms of %s libration parameters. ' ...
             'Identifications are based on orbital frequencies.' conv_str '}\n'], ...
             num_rows, [upper(satellite_str(1)) satellite_str(2:end)]);
    fprintf('\\label{tab:lsfit_%s_unified}\n', satellite_str);

    if print_identified_freqs
        fprintf('\\begin{tabular}{c rrr c rrr c rrr c}\n');
        fprintf('\\hline\\hline\n');
        fprintf('& \\multicolumn{4}{c}{$\\rho$} & \\multicolumn{4}{c}{$\\iota\\sigma$} & \\multicolumn{4}{c}{$\\tau$} \\\\\n');
        fprintf('\\cmidrule(lr){2-5} \\cmidrule(lr){6-9} \\cmidrule(lr){10-13}\n');
        fprintf(['$j$ & ${s}_{j}$ (\\si{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\si{\\radian}) & Identification ' ...
                 '& ${s}_{j}$ (\\si{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\si{\\radian}) & Identification ' ...
                 '& ${s}_{j}$ (\\si{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\si{\\radian}) & Identification \\\\\n']);
    else
        fprintf('\\begin{tabular}{c ccc ccc ccc}\n');
        fprintf('\\hline\\hline\n');
        fprintf('& \\multicolumn{3}{c}{$\\rho$} & \\multicolumn{3}{c}{$\\iota\\sigma$} & \\multicolumn{3}{c}{$\\tau$} \\\\\n');
        fprintf('\\cmidrule(lr){2-4} \\cmidrule(lr){5-7} \\cmidrule(lr){8-10}\n');
        fprintf(['$j$ & ${s}_{j}$ (\\si{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\si{\\radian}) ' ...
                 '& ${s}_{j}$ (\\si{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\si{\\radian}) ' ...
                 '& ${s}_{j}$ (\\si{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\si{\\radian}) \\\\\n']);
    end

    fprintf('\\hline\n');

    for i = 1:num_rows
        T_rho = (1./AFP_rho(i,2))/24;
        T_is  = (1./AFP_iota_sigma(i,2))/24;
        T_tau = (1./AFP_tau(i,2))/24;

        str_T_rho = format_period(T_rho);
        str_T_is  = format_period(T_is);
        str_T_tau = format_period(T_tau);

        if print_identified_freqs
            id_rho = match_freq(AFP_rho(i,2)*24,        ref_freq_table, df_tol);
            id_is  = match_freq(AFP_iota_sigma(i,2)*24, ref_freq_table, df_tol);
            id_tau = match_freq(AFP_tau(i,2)*24,        ref_freq_table, df_tol);

            fprintf('%2d  & %5.2f & %s & %5.2f & %-15s & %5.2f & %s & %5.2f & %-15s & %5.2f & %s & %5.2f & %-15s \\\\\n', ...
                i, ...
                scale_fact_amplitude*AFP_rho(i,1),        str_T_rho, wrapTo2Pi(AFP_rho(i,3)),        id_rho, ...
                scale_fact_amplitude*AFP_iota_sigma(i,1), str_T_is,  wrapTo2Pi(AFP_iota_sigma(i,3)), id_is, ...
                scale_fact_amplitude*AFP_tau(i,1),        str_T_tau, wrapTo2Pi(AFP_tau(i,3)),        id_tau);
        else
            fprintf('%2d  & %5.2f & %s & %5.2f & %5.2f & %s & %5.2f & %5.2f & %s & %5.2f \\\\\n', ...
                i, ...
                scale_fact_amplitude*AFP_rho(i,1),        str_T_rho, wrapTo2Pi(AFP_rho(i,3)), ...
                scale_fact_amplitude*AFP_iota_sigma(i,1), str_T_is,  wrapTo2Pi(AFP_iota_sigma(i,3)), ...
                scale_fact_amplitude*AFP_tau(i,1),        str_T_tau, wrapTo2Pi(AFP_tau(i,3)));
        end
    end

    fprintf('\\hline\n');
    fprintf('\\end{tabular}\n');
    fprintf('\\end{sidewaystable*}\n\n');

    % ---------------------- polynomial coefficients ----------------------
    if nargin >= 4 && ~isempty(poly_fit_rho)
        fprintf(['%% Polynomial coefficients for  rho: [a_n, ..., a_0] = [', repmat('%e ', 1, numel(poly_fit_rho)), ']\n'], poly_fit_rho);
    end
    if nargin >= 5 && ~isempty(poly_fit_iota_sigma)
        fprintf(['%% Polynomial coefficients for isig: [a_n, ..., a_0] = [', repmat('%e ', 1, numel(poly_fit_iota_sigma)), ']\n'], poly_fit_iota_sigma);
    end
    if nargin >= 6 && ~isempty(poly_fit_tau)
        fprintf(['%% Polynomial coefficients for  tau: [a_n, ..., a_0] = [', repmat('%e ', 1, numel(poly_fit_tau)), ']\n'], poly_fit_tau);
    end
end

% =========================================================================
%                              SUBFUNCTIONS
% =========================================================================

function str_T = format_period(T)
    abs_T = abs(T);
    if abs_T < 100
        str_T = sprintf('%8.3f', T);
    elseif abs_T < 1000
        str_T = sprintf('%8.2f', T);
    else
        str_T = sprintf('%8.1f', T);
    end
end

function id_str = match_freq(f_cpd, ref_tab, df_tol)
% Absolute frequency tolerance (cycles/day). Among candidates, the SIMPLEST
% combination wins: fewest arguments, then smallest sum |k|, then smallest
% frequency error.
    if isempty(ref_tab), id_str = ''; return; end

    f_diffs   = abs(abs(ref_tab.Freq_cpd) - abs(f_cpd));
    valid_idx = find(f_diffs <= df_tol);

    if isempty(valid_idx)
        id_str = '';
        return;
    end

    [~, order] = sortrows([ref_tab.Num_Vars(valid_idx), ...
                           ref_tab.Sum_Coeffs(valid_idx), ...
                           f_diffs(valid_idx)]);
    best_idx = valid_idx(order(1));
    id_str   = sprintf('$%s$', ref_tab.Identification(best_idx));
end

function unifiedTable = generate_combination_frequencies()
% Integer combinations (up to 3 arguments, |k| <= 8, sum|k| <= 8) of the 16
% fundamental arguments of the Galilean system (numerical periods from
% Lainey et al. 2006, Table 2).
%
% SIGN CONVENTION -- taken directly from the SIGNED frequencies of
% Lainey et al. (2006), Table 2 (rad/day):
%
%   PROGRADE  (frequency > 0):  L_1..L_4, L_sun, Psi, nu       (indices 1-7)
%       and ALL FOUR pericentric proper modes varpi_1..varpi_4 (indices 9-12):
%       varpi_1 = +2.664253e-3, varpi_2 = +6.779734e-4,
%       varpi_3 = +1.272741e-4, varpi_4 = +3.206510e-5 rad/day.
%       kappa (index 8) is also positive here because we define
%       kappa = 7L_4 - 3L_3 = -rho_Lainey (Lainey's rho = 3L_3 - 7L_4 is
%       listed with frequency -7.79862e-4 rad/day).
%
%   RETROGRADE (frequency < 0): Omega_1..Omega_4 ONLY (indices 13-16):
%       Omega_1 = -2.315096e-3, Omega_2 = -5.692064e-4,
%       Omega_3 = -1.249131e-4, Omega_4 = -3.056126e-5 rad/day.
%
% Cross-check against Lainey's own identification tables: he identifies the
% 0.0135848 / 0.0130341 / 0.0129389 rad/day terms as nu+varpi_2 (462.5 d),
% nu+varpi_3 (482.1 d), nu+varpi_4 (485.6 d), and the 254.6 d / 248.9 d
% terms as 2nu+2Omega_2 / -2nu-Omega_2 (the latter also in Yseboodt &
% Baland 2026, Table 4). These labels are reproduced only with the signs
% above. The old line  baseFreqCpd([9,10,11,12,16]) = -...  had it doubly
% wrong: it flipped the varpi's (which are prograde) and missed
% Omega_1..Omega_3 (which are retrograde).

    varNames = {
        'L_1', 'L_2', 'L_3', 'L_4', 'L_{\odot}', '\Psi', '\nu', '\kappa', ...
        '\varpi_1', '\varpi_2', '\varpi_3', '\varpi_4', ...
        '\Omega_1', '\Omega_2', '\Omega_3', '\Omega_4'};

    basePeriodsDays = [
        1.769; 3.551; 7.154; 16.689; 4332.938; 2059.622; 486.809; 8056.791;
        2358.328; 9267.598; 49367.340; 195950.909; 2714.006; 11038.500; 50300.463; 205593.170];

    baseFreqCpd = 1 ./ basePeriodsDays;
    baseFreqCpd(13:16) = -baseFreqCpd(13:16);   % <-- ONLY the nodes Omega_1..Omega_4 are retrograde

    max_vars = 3;
    sum_max  = 8;

    % --- coefficient tuples per number of variables (no zeros, canonical) ---
    tuples = cell(max_vars,1);
    k_range = -sum_max:sum_max;
    for n = 1:max_vars
        if n == 1
            K = k_range(:);
        else
            grids = cell(1,n);
            [grids{1:n}] = ndgrid(k_range);
            K = zeros(numel(grids{1}), n);
            for j = 1:n, K(:,j) = grids{j}(:); end
        end
        keep = all(K ~= 0, 2) & sum(abs(K),2) <= sum_max & K(:,1) > 0;  % canonical: first coeff > 0
        tuples{n} = K(keep,:);
    end

    % --- assemble all combinations ---
    rows_label = strings(0,1);  rows_f = [];  rows_nv = [];  rows_sc = [];
    for n = 1:max_vars
        idx_combos = nchoosek(1:16, n);
        K = tuples{n};
        nK = size(K,1);
        for c = 1:size(idx_combos,1)
            cols = idx_combos(c,:);
            f = K * reshape(baseFreqCpd(cols), [], 1);    % cycles/day (signed)
            ok = (f ~= 0) & (abs(1./f) > 1.0);            % drop sub-day reference periods
            if ~any(ok), continue; end
            Kok = K(ok,:);  fok = f(ok);
            lab = strings(size(Kok,1),1);
            for r = 1:size(Kok,1)
                s = "";
                for j = 1:n
                    k = Kok(r,j);
                    if k > 0 && s ~= "", s = s + "+"; end
                    if k < 0, s = s + "-"; end
                    a = abs(k);
                    if a == 1, s = s + varNames{cols(j)};
                    else,      s = s + a + varNames{cols(j)};
                    end
                end
                lab(r) = s;
            end
            rows_label = [rows_label; lab];               %#ok<AGROW>
            rows_f     = [rows_f;     fok];               %#ok<AGROW>
            rows_nv    = [rows_nv;    repmat(n, sum(ok), 1)];       %#ok<AGROW>
            rows_sc    = [rows_sc;    sum(abs(Kok),2)];   %#ok<AGROW>
        end
    end

    [rows_label, iu] = unique(rows_label, 'stable');
    unifiedTable = table(rows_label, rows_f(iu), rows_nv(iu), rows_sc(iu), ...
        'VariableNames', {'Identification', 'Freq_cpd', 'Num_Vars', 'Sum_Coeffs'});
end

%{
function table_LaTeX_AFP_lib(AFP_rho, AFP_iota_sigma, AFP_tau, poly_fit_rho, poly_fit_iota_sigma, poly_fit_tau, satellite_str, num_freq_trunc, print_identified_freqs, tolerance_pct, max_period_tu)
    

    if nargin < 8 || isempty(num_freq_trunc)
        num_freq_trunc = 25;
    end
    
    % Argomenti opzionali per l'identificazione
    if nargin < 9 || isempty(print_identified_freqs)
        print_identified_freqs = false;
    end
    if nargin < 10 || isempty(tolerance_pct)
        tolerance_pct = 0.1; % Tolleranza di default dello 0.1% sul periodo
    end


    if nargin < 11 || isempty(max_period_tu)
        max_period_tu = Inf; % Nessun limite di default
    end
    
    % Stampa parametri
    fprintf('Tolerance for frequency identification: %.3f %% (on period)\n', tolerance_pct);
    if max_period_tu < Inf
        fprintf('Filtering out periods longer than: %.1f days\n', max_period_tu);
    end

    % --- FILTRAGGIO PERIODI TROPPO LUNGHI ---
    % Elimina le righe dove il periodo supera max_period_days
    % Il periodo in giorni è calcolato in base alla conversione del tuo codice: abs((1./f)/24)
    if max_period_tu < Inf
        valid_rho = abs((1./AFP_rho(:,2))) <= max_period_tu;
        AFP_rho = AFP_rho(valid_rho, :);
        
        valid_is = abs((1./AFP_iota_sigma(:,2))) <= max_period_tu;
        AFP_iota_sigma = AFP_iota_sigma(valid_is, :);
        
        valid_tau = abs((1./AFP_tau(:,2))) <= max_period_tu;
        AFP_tau = AFP_tau(valid_tau, :);
    end

    % Generazione tabella frequenze in background se richiesto
    if print_identified_freqs
        ref_freq_table = generate_combination_frequencies();
    else
        ref_freq_table = table();
    end
    
    % Sorting per ampiezza decrescente
    [~, idx_rho] = sort(AFP_rho(:,1), 'descend');
    AFP_rho = AFP_rho(idx_rho, :);
    [~, idx_iota_sigma] = sort(AFP_iota_sigma(:,1), 'descend');
    AFP_iota_sigma = AFP_iota_sigma(idx_iota_sigma, :);
    [~, idx_tau] = sort(AFP_tau(:,1), 'descend');
    AFP_tau = AFP_tau(idx_tau, :);
    
    num_rows = min([num_freq_trunc, size(AFP_rho,1), size(AFP_iota_sigma,1), size(AFP_tau,1)]);
    % Scala ampiezze
    scale_fact_amplitude = 1e6; sfa_str = 'e-6';
    % If scale_fact_amplitude = 1e6, REPLACE: (\\SI{%s}{rad}) ----> (\\unit{\\micro\\radian})

    % --- Inizio Stampa LaTeX ---
    fprintf('\n');
    fprintf('\\begin{sidewaystable*}[h!]\n');
    fprintf('\\centering\n');                                                                                                                              
    fprintf('\\caption{Amplitudes $s_j$, periods $T_j$ and phases $\\phi_j$ of the main %d sine terms of %s libration parameters. Identifications are based on orbital frequencies.}\n', num_rows, [upper(satellite_str(1)) satellite_str(2:end)]);
    fprintf('\\label{tab:lsfit_%s_unified}\n', satellite_str);
    
    if print_identified_freqs
        fprintf('\\begin{tabular}{c rrr c rrr c rrr c}\n');
        fprintf('\\hline\\hline\n');
        fprintf('& \\multicolumn{4}{c}{$\\rho$} & \\multicolumn{4}{c}{$\\iota\\sigma$} & \\multicolumn{4}{c}{$\\tau$} \\\\\n');
        fprintf('\\cmidrule(lr){2-5} \\cmidrule(lr){6-9} \\cmidrule(lr){10-13}\n');
        fprintf('$j$ & ${s}_{j}$ (\\unit{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\unit{\\radian}) & Identification & ${s}_{j}$ (\\unit{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\unit{\\radian}) & Identification & ${s}_{j}$ (\\unit{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\unit{\\radian}) & Identification \\\\\n', sfa_str, sfa_str, sfa_str);
    else
        fprintf('\\begin{tabular}{c ccc ccc ccc}\n');
        fprintf('\\hline\\hline\n');
        fprintf('& \\multicolumn{3}{c}{$\\rho$} & \\multicolumn{3}{c}{$\\iota\\sigma$} & \\multicolumn{3}{c}{$\\tau$} \\\\\n');
        fprintf('\\cmidrule(lr){2-4} \\cmidrule(lr){5-7} \\cmidrule(lr){8-10}\n');
        fprintf('$j$ & ${s}_{j}$ (\\unit{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\unit{\\radian}) & ${s}_{j}$ (\\unit{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j} (\\unit{\\radian})$ & ${s}_{j}$ (\\unit{\\micro\\radian}) & $T_j$ (days) & $\\phi_{j}$ (\\unit{\\radian})\\\\\n', sfa_str, sfa_str, sfa_str);
    end
    
    fprintf('\\hline\n');
    
    for i = 1:num_rows
        % Calculate periods
        T_rho = (1./AFP_rho(i,2))/24;
        T_is  = (1./AFP_iota_sigma(i,2))/24;
        T_tau = (1./AFP_tau(i,2))/24;

        % Format periods dynamically
        str_T_rho = format_period(T_rho);
        str_T_is  = format_period(T_is);
        str_T_tau = format_period(T_tau);

        if print_identified_freqs
            % Cerchiamo i match passando tolleranza percentuale e la frequenza in cicli/giorno
            id_rho = match_freq(AFP_rho(i,2)*24, ref_freq_table, tolerance_pct);
            id_is  = match_freq(AFP_iota_sigma(i,2)*24, ref_freq_table, tolerance_pct);
            id_tau = match_freq(AFP_tau(i,2)*24, ref_freq_table, tolerance_pct);
            
            % Using %s for periods since they are already formatted strings
            fprintf('%2d  & %5.2f & %s & %5.2f & %-15s & %5.2f & %s & %5.2f & %-15s & %5.2f & %s & %5.2f & %-15s \\\\\n', ...
                i, ...
                scale_fact_amplitude*AFP_rho(i,1), str_T_rho, wrapTo2Pi(AFP_rho(i,3)), id_rho, ...
                scale_fact_amplitude*AFP_iota_sigma(i,1), str_T_is, wrapTo2Pi(AFP_iota_sigma(i,3)), id_is, ...
                scale_fact_amplitude*AFP_tau(i,1), str_T_tau, wrapTo2Pi(AFP_tau(i,3)), id_tau);
        else
            fprintf('%2d  & %5.2f & %s & %5.2f & %5.2f & %s & %5.2f & %5.2f & %s & %5.2f \\\\\n', ...
                i, ...
                scale_fact_amplitude*AFP_rho(i,1), str_T_rho, wrapTo2Pi(AFP_rho(i,3)), ...
                scale_fact_amplitude*AFP_iota_sigma(i,1), str_T_is, wrapTo2Pi(AFP_iota_sigma(i,3)), ...
                scale_fact_amplitude*AFP_tau(i,1), str_T_tau, wrapTo2Pi(AFP_tau(i,3)));
        end
    end
    
    fprintf('\\hline\n');
    fprintf('\\end{tabular}\n');
    fprintf('\\end{sidewaystable*}\n\n');
    % =========================================================================
    % Stampa dei coefficienti polinomiali
    % =========================================================================
    if nargin >= 4 && ~isempty(poly_fit_rho)
        formatSpec = ['%% Polynomial coefficients for  ρ: [a_n, ..., a_0] = [', repmat('%e ', 1, length(poly_fit_rho)), ']\n']; 
        fprintf(formatSpec, poly_fit_rho);
    end
    if nargin >= 5 && ~isempty(poly_fit_iota_sigma)
        formatSpec = ['%% Polynomial coefficients for ισ: [a_n, ..., a_0] = [', repmat('%e ', 1, length(poly_fit_iota_sigma)), ']\n'];
        fprintf(formatSpec, poly_fit_iota_sigma);
    end
    if nargin >= 6 && ~isempty(poly_fit_tau)
        formatSpec = ['%% Polynomial coefficients for  τ: [a_n, ..., a_0] = [', repmat('%e ', 1, length(poly_fit_tau)), ']\n'];
        fprintf(formatSpec, poly_fit_tau);
    end
end

% =========================================================================
% SOTTOFUNZIONI DI SUPPORTO
% =========================================================================
function str_T = format_period(T)
    % Dynamically formats the period based on its magnitude
    abs_T = abs(T);
    if abs_T < 100
        str_T = sprintf('%8.3f', T);
    elseif abs_T < 1000
        str_T = sprintf('%8.2f', T);
    elseif abs_T < 10000
        str_T = sprintf('%8.1f', T);
    else
        str_T = sprintf('%8.1f', T);
    end
end

function id_str = match_freq(f_cpd, ref_tab, tol_pct)
    if isempty(ref_tab), id_str = ''; return; end
    
    tol_frac = tol_pct / 100;
    target_period = abs(1 / f_cpd);
    ref_periods = abs(1 ./ ref_tab.Freq_cpd);
    
    % Differenza relativa: |(T_ref - T_target) / T_target|
    rel_diffs = abs(ref_periods - target_period) / target_period;
    
    % Trova tutti gli indici che rientrano nella tolleranza
    valid_idx = find(rel_diffs <= tol_frac);
    
    if isempty(valid_idx)
        id_str = ''; 
        return;
    end
    
    % Estrai i dati solo per i candidati validi
    cand_diffs = rel_diffs(valid_idx);
    cand_vars = ref_tab.Num_Vars(valid_idx);
    cand_coeffs = ref_tab.Sum_Coeffs(valid_idx);
    
    % Priorità di ordinamento:
    % 1. Minor numero di variabili (più semplice)
    % 2. Minore somma dei coefficienti (più semplice)
    % 3. Minore errore relativo (più accurato)
    sort_matrix = [cand_vars, cand_coeffs, cand_diffs];
    [~, sort_order] = sortrows(sort_matrix);
    
    % Seleziona l'indice originale del miglior candidato
    best_idx = valid_idx(sort_order(1));
    id_str = sprintf('$%s$', ref_tab.Identification(best_idx));
end

function unifiedTable = generate_combination_frequencies()
    %% 1. Frequenze Base (Lainey 2006)
    varNames = {
        'L_1', 'L_2', 'L_3', 'L_4', 'L_{\odot}', '\Psi', '\nu', '\kappa', ...
        '\varpi_1', '\varpi_2', '\varpi_3', '\varpi_4', '\Omega_1', '\Omega_2', '\Omega_3', '\Omega_4'};
        
    basePeriodsDays = [
        1.769; 3.551; 7.154; 16.689; 4332.938; 2059.622; 486.809; 8056.791;
        2358.328; 9267.598; 49367.340; 195950.909; 2714.006; 11038.500; 50300.463; 205593.170];
    baseFreqCpd = 1 ./ basePeriodsDays;
    baseFreqCpd([9, 10, 11, 12, 16]) = -baseFreqCpd([9, 10, 11, 12, 16]);
    
    %% 2. Generazione Combinazioni (Fino a 4 variabili, coeff <= 50, sum <= 8)
    max_vars = 3;
    coeff_max = 10;  
    sum_max = 8;     
    
    use_absolute_sum = true; 
    
    if use_absolute_sum
        eff_coeff_max = min(coeff_max, sum_max);
    else
        eff_coeff_max = coeff_max; 
    end
    k_range = -eff_coeff_max:eff_coeff_max;
    
    [K1, K2, K3, K4] = ndgrid(k_range, k_range, k_range, k_range);
    C_grid = [K1(:), K2(:), K3(:), K4(:)];
    C_grid(all(C_grid == 0, 2), :) = []; 
    
    if use_absolute_sum
        valid = sum(abs(C_grid), 2) <= sum_max;
    else
        valid = sum(C_grid, 2) <= sum_max;
    end
    C_filtered = C_grid(valid, :);
    
    fullMatrix_cell = cell(max_vars, 1);
    
    for n = 1:max_vars
        idx_combos = nchoosek(1:16, n);
        
        if n == max_vars
            C_n = C_filtered(all(C_filtered(:, 1:n) ~= 0, 2), 1:n);
        else
            mask = all(C_filtered(:, 1:n) ~= 0, 2) & all(C_filtered(:, n+1:end) == 0, 2);
            C_n = C_filtered(mask, 1:n);
        end
        
        num_C = size(C_n, 1);
        num_combos = size(idx_combos, 1);
        
        tmp_matrix = zeros(num_C * num_combos, 16);
        for i = 1:num_combos
            start_idx = (i-1)*num_C + 1;
            end_idx = i*num_C;
            tmp_matrix(start_idx:end_idx, idx_combos(i, :)) = C_n;
        end
        fullMatrix_cell{n} = tmp_matrix;
    end
    
    fullMatrix = vertcat(fullMatrix_cell{:});
    
    for r = 1:size(fullMatrix, 1)
        idx = find(fullMatrix(r, :), 1);
        if ~isempty(idx) && fullMatrix(r, idx) < 0
            fullMatrix(r, :) = -fullMatrix(r, :); 
        end
    end
    fullMatrix = unique(fullMatrix, 'rows');
    
    freqCpd = fullMatrix * baseFreqCpd;
    valid = abs(1./freqCpd) > 1.0;
    fullMatrix = fullMatrix(valid, :);
    freqCpd = freqCpd(valid);
    
    % --- NUOVO: Calcolo metriche di complessità per il tie-breaking ---
    num_vars = sum(fullMatrix ~= 0, 2);
    sum_coeffs = sum(abs(fullMatrix), 2);
    
    %% 3. Formattazione Variabili LaTeX
    formulas = strings(size(fullMatrix, 1), 1);
    for i = 1:size(fullMatrix, 1)
        str = "";
        for j = 1:16
            c = fullMatrix(i, j);
            if c ~= 0
                if c > 0 && str ~= "", str = str + "+"; end
                if c < 0, str = str + "-"; end
                
                abs_c = abs(c);
                if abs_c == 1
                    str = str + varNames{j};
                else
                    str = str + abs_c + varNames{j}; 
                end
            end
        end
        formulas(i) = str;
    end
    
    % Salva anche Num_Vars e Sum_Coeffs nella tabella
    unifiedTable = table(formulas, freqCpd, num_vars, sum_coeffs, ...
        'VariableNames', {'Identification', 'Freq_cpd', 'Num_Vars', 'Sum_Coeffs'});
end


%{
function table_LaTeX_AFP_lib(AFP_rho, AFP_iota_sigma, AFP_tau, poly_fit_rho, poly_fit_iota_sigma, poly_fit_tau, satellite_str, num_freq_trunc, print_identified_freqs, tolerance_pct)
    
    if nargin < 8 || isempty(num_freq_trunc)
        num_freq_trunc = 25;
    end
    
    % Argomenti opzionali per l'identificazione
    if nargin < 9 || isempty(print_identified_freqs)
        print_identified_freqs = false;
    end
    if nargin < 10 || isempty(tolerance_pct)
        tolerance_pct = 0.1; % Tolleranza di default dello 0.1% sul periodo
    end
    % Print tolerance value
    fprintf('Tolerance for frequency identification: %.3f %% (on period)\n', tolerance_pct);
    % Generazione tabella frequenze in background se richiesto
    if print_identified_freqs
        ref_freq_table = generate_combination_frequencies();
    else
        ref_freq_table = table();
    end
    % Sorting per ampiezza decrescente
    [~, idx_rho] = sort(AFP_rho(:,1), 'descend');
    AFP_rho = AFP_rho(idx_rho, :);
    [~, idx_iota_sigma] = sort(AFP_iota_sigma(:,1), 'descend');
    AFP_iota_sigma = AFP_iota_sigma(idx_iota_sigma, :);
    [~, idx_tau] = sort(AFP_tau(:,1), 'descend');
    AFP_tau = AFP_tau(idx_tau, :);
    
    num_rows = min([num_freq_trunc, size(AFP_rho,1), size(AFP_iota_sigma,1), size(AFP_tau,1)]);
    % Scala ampiezze
    scale_fact_amplitude = 1e6; sfa_str = 'e-6';

    % --- Inizio Stampa LaTeX ---
    fprintf('\n');
    fprintf('\\begin{sidewaystable*}[h!]\n');
    fprintf('\\centering\n');                                                                                                                              
    fprintf('\\caption{Amplitudes $s_j$, periods $T_j$ and phases $\\phi_j$ of the main %d sine terms of %s libration parameters. Identifications are based on orbital frequencies.}\n', num_rows, [upper(satellite_str(1)) satellite_str(2:end)]);
    fprintf('\\label{tab:lsfit_%s_unified}\n', satellite_str);
    
    if print_identified_freqs
        fprintf('\\begin{tabular}{c rrr c rrr c rrr c}\n');
        fprintf('\\hline\\hline\n');
        fprintf('& \\multicolumn{4}{c}{$\\rho$} & \\multicolumn{4}{c}{$\\iota\\sigma$} & \\multicolumn{4}{c}{$\\tau$} \\\\\n');
        fprintf('\\cmidrule(lr){2-5} \\cmidrule(lr){6-9} \\cmidrule(lr){10-13}\n');
        fprintf('$j$ & ${s}_{j}$ (\\SI{%s}{rad}) & $T_j$ (days) & $\\phi_{j}$ & Identification & ${s}_{j}$ (\\SI{%s}{rad}) & $T_j$ (days) & $\\phi_{j}$ & Identification & ${s}_{j}$ (\\SI{%s}{rad}) & $T_j$ (days) & $\\phi_{j}$ & Identification \\\\\n', sfa_str, sfa_str, sfa_str);
    else
        fprintf('\\begin{tabular}{c ccc ccc ccc}\n');
        fprintf('\\hline\\hline\n');
        fprintf('& \\multicolumn{3}{c}{$\\rho$} & \\multicolumn{3}{c}{$\\iota\\sigma$} & \\multicolumn{3}{c}{$\\tau$} \\\\\n');
        fprintf('\\cmidrule(lr){2-4} \\cmidrule(lr){5-7} \\cmidrule(lr){8-10}\n');
        fprintf('$j$ & ${s}_{j}$ (\\SI{%s}{rad}) & $T_j$ (days) & $\\phi_{j}$ & ${s}_{j}$ (\\SI{%s}{rad}) & $T_j$ (days) & $\\phi_{j}$ & ${s}_{j}$ (\\SI{%s}{rad}) & $T_j$ (days) & $\\phi_{j}$ \\\\\n', sfa_str, sfa_str, sfa_str);
    end
    
    fprintf('\\hline\n');
    
    for i = 1:num_rows
        if print_identified_freqs
            % Cerchiamo i match passando tolleranza percentuale e la frequenza in cicli/giorno
            id_rho = match_freq(AFP_rho(i,2)*24, ref_freq_table, tolerance_pct);
            id_is  = match_freq(AFP_iota_sigma(i,2)*24, ref_freq_table, tolerance_pct);
            id_tau = match_freq(AFP_tau(i,2)*24, ref_freq_table, tolerance_pct);
            
            fprintf('%2d  & %.3f & %8.3f & %5.3f & %-15s & %.3f & %8.3f & %5.3f & %-15s & %.3f & %8.3f & %5.3f & %-15s \\\\\n', ...
                i, ...
                scale_fact_amplitude*AFP_rho(i,1), (1./AFP_rho(i,2))/24, wrapTo2Pi(AFP_rho(i,3)), id_rho, ...
                scale_fact_amplitude*AFP_iota_sigma(i,1), (1./AFP_iota_sigma(i,2))/24, wrapTo2Pi(AFP_iota_sigma(i,3)), id_is, ...
                scale_fact_amplitude*AFP_tau(i,1), (1./AFP_tau(i,2))/24, wrapTo2Pi(AFP_tau(i,3)), id_tau);
        else
            fprintf('%2d  & %.3f & %8.3f & %5.3f & %.6f & %8.3f & %5.3f & %.3f & %8.3f & %5.3f \\\\\n', ...
                i, ...
                scale_fact_amplitude*AFP_rho(i,1), (1./AFP_rho(i,2))/24, wrapTo2Pi(AFP_rho(i,3)), ...
                scale_fact_amplitude*AFP_iota_sigma(i,1), (1./AFP_iota_sigma(i,2))/24, wrapTo2Pi(AFP_iota_sigma(i,3)), ...
                scale_fact_amplitude*AFP_tau(i,1), (1./AFP_tau(i,2))/24, wrapTo2Pi(AFP_tau(i,3)));
        end
    end
    
    fprintf('\\hline\n');
    fprintf('\\end{tabular}\n');
    fprintf('\\end{sidewaystable*}\n\n');
    % =========================================================================
    % Stampa dei coefficienti polinomiali
    % =========================================================================
    if nargin >= 4 && ~isempty(poly_fit_rho)
        formatSpec = ['%% Polynomial coefficients for  ρ: [a_n, ..., a_0] = [', repmat('%e ', 1, length(poly_fit_rho)), ']\n']; 
        fprintf(formatSpec, poly_fit_rho);
    end
    if nargin >= 5 && ~isempty(poly_fit_iota_sigma)
        formatSpec = ['%% Polynomial coefficients for ισ: [a_n, ..., a_0] = [', repmat('%e ', 1, length(poly_fit_iota_sigma)), ']\n'];
        fprintf(formatSpec, poly_fit_iota_sigma);
    end
    if nargin >= 6 && ~isempty(poly_fit_tau)
        formatSpec = ['%% Polynomial coefficients for  τ: [a_n, ..., a_0] = [', repmat('%e ', 1, length(poly_fit_tau)), ']\n'];
        fprintf(formatSpec, poly_fit_tau);
    end
end

% =========================================================================
% SOTTOFUNZIONI DI SUPPORTO
% =========================================================================
function id_str = match_freq(f_cpd, ref_tab, tol_pct)
    if isempty(ref_tab), id_str = ''; return; end
    
    tol_frac = tol_pct / 100;
    target_period = abs(1 / f_cpd);
    ref_periods = abs(1 ./ ref_tab.Freq_cpd);
    
    % Differenza relativa: |(T_ref - T_target) / T_target|
    rel_diffs = abs(ref_periods - target_period) / target_period;
    
    % Trova tutti gli indici che rientrano nella tolleranza
    valid_idx = find(rel_diffs <= tol_frac);
    
    if isempty(valid_idx)
        id_str = ''; 
        return;
    end
    
    % Estrai i dati solo per i candidati validi
    cand_diffs = rel_diffs(valid_idx);
    cand_vars = ref_tab.Num_Vars(valid_idx);
    cand_coeffs = ref_tab.Sum_Coeffs(valid_idx);
    
    % Priorità di ordinamento:
    % 1. Minor numero di variabili (più semplice)
    % 2. Minore somma dei coefficienti (più semplice)
    % 3. Minore errore relativo (più accurato)
    sort_matrix = [cand_vars, cand_coeffs, cand_diffs];
    [~, sort_order] = sortrows(sort_matrix);
    
    % Seleziona l'indice originale del miglior candidato
    best_idx = valid_idx(sort_order(1));
    id_str = sprintf('$%s$', ref_tab.Identification(best_idx));
end

function unifiedTable = generate_combination_frequencies()
    %% 1. Frequenze Base (Lainey 2006)
    varNames = {
        'L_1', 'L_2', 'L_3', 'L_4', 'L_{\odot}', '\Psi', '\nu', '\kappa', ...
        '\varpi_1', '\varpi_2', '\varpi_3', '\varpi_4', '\Omega_1', '\Omega_2', '\Omega_3', '\Omega_4'};
        
    basePeriodsDays = [
        1.769; 3.551; 7.154; 16.689; 4332.938; 2059.622; 486.809; 8056.791;
        2358.328; 9267.598; 49367.340; 195950.909; 2714.006; 11038.500; 50300.463; 205593.170];
    baseFreqCpd = 1 ./ basePeriodsDays;
    baseFreqCpd([9, 10, 11, 12, 16]) = -baseFreqCpd([9, 10, 11, 12, 16]);
    
    %% 2. Generazione Combinazioni (Fino a 4 variabili, coeff <= 50, sum <= 8)
    max_vars = 4;
    coeff_max = 10;  
    sum_max = 8;     
    
    use_absolute_sum = true; 
    
    if use_absolute_sum
        eff_coeff_max = min(coeff_max, sum_max);
    else
        eff_coeff_max = coeff_max; 
    end
    k_range = -eff_coeff_max:eff_coeff_max;
    
    [K1, K2, K3, K4] = ndgrid(k_range, k_range, k_range, k_range);
    C_grid = [K1(:), K2(:), K3(:), K4(:)];
    C_grid(all(C_grid == 0, 2), :) = []; 
    
    if use_absolute_sum
        valid = sum(abs(C_grid), 2) <= sum_max;
    else
        valid = sum(C_grid, 2) <= sum_max;
    end
    C_filtered = C_grid(valid, :);
    
    fullMatrix_cell = cell(max_vars, 1);
    
    for n = 1:max_vars
        idx_combos = nchoosek(1:16, n);
        
        if n == max_vars
            C_n = C_filtered(all(C_filtered(:, 1:n) ~= 0, 2), 1:n);
        else
            mask = all(C_filtered(:, 1:n) ~= 0, 2) & all(C_filtered(:, n+1:end) == 0, 2);
            C_n = C_filtered(mask, 1:n);
        end
        
        num_C = size(C_n, 1);
        num_combos = size(idx_combos, 1);
        
        tmp_matrix = zeros(num_C * num_combos, 16);
        for i = 1:num_combos
            start_idx = (i-1)*num_C + 1;
            end_idx = i*num_C;
            tmp_matrix(start_idx:end_idx, idx_combos(i, :)) = C_n;
        end
        fullMatrix_cell{n} = tmp_matrix;
    end
    
    fullMatrix = vertcat(fullMatrix_cell{:});
    
    for r = 1:size(fullMatrix, 1)
        idx = find(fullMatrix(r, :), 1);
        if ~isempty(idx) && fullMatrix(r, idx) < 0
            fullMatrix(r, :) = -fullMatrix(r, :); 
        end
    end
    fullMatrix = unique(fullMatrix, 'rows');
    
    freqCpd = fullMatrix * baseFreqCpd;
    valid = abs(1./freqCpd) > 1.0;
    fullMatrix = fullMatrix(valid, :);
    freqCpd = freqCpd(valid);
    
    % --- NUOVO: Calcolo metriche di complessità per il tie-breaking ---
    num_vars = sum(fullMatrix ~= 0, 2);
    sum_coeffs = sum(abs(fullMatrix), 2);
    
    %% 3. Formattazione Variabili LaTeX
    formulas = strings(size(fullMatrix, 1), 1);
    for i = 1:size(fullMatrix, 1)
        str = "";
        for j = 1:16
            c = fullMatrix(i, j);
            if c ~= 0
                if c > 0 && str ~= "", str = str + "+"; end
                if c < 0, str = str + "-"; end
                
                abs_c = abs(c);
                if abs_c == 1
                    str = str + varNames{j};
                else
                    str = str + abs_c + varNames{j}; 
                end
            end
        end
        formulas(i) = str;
    end
    
    % Salva anche Num_Vars e Sum_Coeffs nella tabella
    unifiedTable = table(formulas, freqCpd, num_vars, sum_coeffs, ...
        'VariableNames', {'Identification', 'Freq_cpd', 'Num_Vars', 'Sum_Coeffs'});
end
%}

%}