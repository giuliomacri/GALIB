function [sigma_free_lib, sigma_free_prec, sigma_free_nut, ...
          sigma_free_wobble1, sigma_free_wobble2] = ...
    table_LaTeX_inertia2free_modes(P_field, mean_motion, satellite_str, ...
                                  P_mantle, time_unit, opts)

    if nargin <= 3
        P_mantle = P_field;
    end

    % OPTS (optional): omit it and every formula below is exactly what it was,
    % i.e. the synchronous-satellite case. Only a body in a non-synchronous
    % spin-orbit resonance needs it.
    %   opts.resonance : spin/orbit ratio (1 = synchronous, 3/2 = Mercury)
    %   opts.ecc       : orbital eccentricity, for the libration Hansen factor
    %   opts.Cm_over_C : mantle fraction of the polar moment (1 = whole body)
    if nargin < 6 || isempty(opts), opts = struct(); end
    if ~isfield(opts,'resonance') || isempty(opts.resonance), opts.resonance = 1;   end
    if ~isfield(opts,'ecc')       || isempty(opts.ecc),       opts.ecc       = 0;   end
    if ~isfield(opts,'Cm_over_C') || isempty(opts.Cm_over_C), opts.Cm_over_C = 1;   end

    % Hansen/eccentricity factor in the free libration frequency.
    % Synchronous: G ~ 1 (historical behaviour, kept exactly).
    % 3:2 resonance: G_201(e) = 7e/2 - 123e^3/16 + 489e^5/128  (Peale 1972).
    if abs(opts.resonance - 1) < eps
        G_res = 1;
    else
        e_    = opts.ecc;
        G_res = (7/2)*e_ - (123/16)*e_^3 + (489/128)*e_^5;
        warning(['table_LaTeX_inertia2free_modes: this body is in a %g:1 ' ...
                 'spin-orbit resonance. ONLY the free LIBRATION period below ' ...
                 'is valid for it (corrected here with the G_201(e) Hansen ' ...
                 'factor and the mantle moment C_m). eigf1, eigf2 and hence ' ...
                 'the PRECESSION, NUTATION and WOBBLE rows are the ' ...
                 'synchronous-satellite formulas and are NOT valid here -- ' ...
                 'they need re-deriving from the linearised pole equations ' ...
                 'with Omega = %g*n. Do not quote them.'], ...
                 opts.resonance, opts.resonance);
    end

    % ---------------------------------------------------------------------
    % Constants
    % ---------------------------------------------------------------------
    sec_per_day  = 86400;

    % ---------------------------------------------------------------------
    % Inertia combinations
    % ---------------------------------------------------------------------
    alpha = (P_field(3) - P_field(2)) / P_mantle(1);
    beta  = (P_field(3) - P_field(1)) / P_mantle(2);
    % The longitudinal libration is a MANTLE mode when the core is decoupled,
    % so it uses C_m, not the whole-body C. Cm_over_C = 1 keeps the old value.
    gamma = (P_field(2) - P_field(1)) / (opts.Cm_over_C * P_mantle(3));

    warning("Free modes moments of inertia to be checked, for the ocean case")

    % ---------------------------------------------------------------------
    % Eigenfrequencies (rad / TU)
    % ---------------------------------------------------------------------
    eigf1 = mean_motion * (1 + (3/2)*beta);
    eigf2 = 2 * mean_motion * sqrt(alpha * beta);
    eigf3 = mean_motion * sqrt(3 * gamma * G_res);

     % ---------------------------------------------------------------------

    % Eigenfrequencies diagnostics

    % ---------------------------------------------------------------------

    fprintf('\n--- Eigenfrequencies -----------------------------------------\n');

    eigf = [eigf1, eigf2, eigf3];

    names = {'eigf1','eigf2','eigf3'};

    for k = 1:3

        freq_day = eigf(k)/(2*pi)/time_unit * sec_per_day; % cycles/day

        period_day = 1/abs(freq_day);

        period_year = period_day/365.25;

        fprintf('%s = %.15e rad/TU\n', names{k}, eigf(k));

        fprintf('     = %.6e day^-1, T = %.4f days = %.4f years\n', ...
                freq_day, period_day, period_year);

    end

    fprintf('--------------------------------------------------------------\n\n');
    
    % ---------------------------------------------------------------------
    % Frequencies: cycles per time_unit
    % ---------------------------------------------------------------------
    % NOTE: the +/- shifts below are by the mean motion, which is the SPIN
    % rate only for a synchronous satellite. They are left as-is on purpose:
    % eigf1 and eigf2 are themselves built around n for the synchronous case
    % (eigf1 = n(1 + 3*beta/2) exists so that eigf1 - n is the slow free
    % precession), so replacing n by 1.5n here does not "correct" anything --
    % it turns the 700-year free precession into a meaningless ~176-day
    % number. A non-synchronous body needs eigf1 and eigf2 re-derived from
    % the linearised pole equations with Omega = resonance*n, not a patched
    % shift. See the warning above.
    sigma_free_lib     = abs(eigf3)              / (2*pi);
    sigma_free_prec    = abs(eigf1 - mean_motion)/ (2*pi);
    sigma_free_nut     = abs(eigf1 + mean_motion)/ (2*pi);
    sigma_free_wobble1 = abs(eigf2 - mean_motion)/ (2*pi);
    sigma_free_wobble2 = abs(eigf2 + mean_motion)/ (2*pi);


    % ---------------------------------------------------------------------
    % Frequencies: cycles per second
    % ---------------------------------------------------------------------
    sigma_free_lib_s     = abs(eigf3)              / (2*pi) / time_unit;
    sigma_free_prec_s    = abs(eigf1 - mean_motion)/ (2*pi) / time_unit;
    sigma_free_nut_s     = abs(eigf1 + mean_motion)/ (2*pi) / time_unit;
    sigma_free_wobble1_s = abs(eigf2 - mean_motion)/ (2*pi) / time_unit;
    sigma_free_wobble2_s = abs(eigf2 + mean_motion)/ (2*pi) / time_unit;


    % ---------------------------------------------------------------------
    % Convert to cycles per day
    % ---------------------------------------------------------------------
    sigma_free_lib_d     = sigma_free_lib_s     * sec_per_day;
    sigma_free_prec_d    = sigma_free_prec_s    * sec_per_day;
    sigma_free_nut_d     = sigma_free_nut_s     * sec_per_day;
    sigma_free_wobble1_d = sigma_free_wobble1_s * sec_per_day;
    sigma_free_wobble2_d = sigma_free_wobble2_s * sec_per_day;

    % ---------------------------------------------------------------------
    % Periods (days)
    % ---------------------------------------------------------------------
    T_prec_d         = 1 / sigma_free_prec_d;
    T_nut_d          = 1 / sigma_free_nut_d;
    T_lib_d          = 1 / sigma_free_lib_d;
    T_wobble_plus_d  = 1 / sigma_free_wobble2_d;
    T_wobble_minus_d = 1 / sigma_free_wobble1_d;

    % ---------------------------------------------------------------------
    % Mean motion diagnostics
    % ---------------------------------------------------------------------
    n_rad_s  = mean_motion / time_unit;
    n_cyc_d  = n_rad_s / (2*pi) * sec_per_day;

    fprintf('--- Free periods --------------------------------------------\n')
    fprintf('mean motion (n) = %.6f rad/day\n', ...
        n_rad_s * sec_per_day);
    fprintf('\\nu_{orbit}     = %.3e day^-1, T = %.4f days = %.4f years\n', ...
        n_cyc_d, 1/n_cyc_d, 1/n_cyc_d/365.25);

    fprintf('\\nu_{f,prec}    = %.3e day^-1, T = %.4f days = %.4f years\n', ...
        sigma_free_prec_d, T_prec_d, T_prec_d/365.25);
    fprintf('\\nu_{f,nut}     = %.3e day^-1, T = %.4f days = %.4f years\n', ...
        sigma_free_nut_d, T_nut_d, T_nut_d/365.25);
    fprintf('\\nu_{f,lib}     = %.3e day^-1, T = %.4f days = %.4f years\n', ...
        sigma_free_lib_d, T_lib_d, T_lib_d/365.25);
    fprintf('\\nu_{f,wobble1} = %.3e day^-1, T = %.4f days = %.4f years\n', ...
        sigma_free_wobble1_d, T_wobble_minus_d, T_wobble_minus_d/365.25);
    fprintf('\\nu_{f,wobble2} = %.3e day^-1, T = %.4f days = %.4f years\n', ...
        sigma_free_wobble2_d, T_wobble_plus_d, T_wobble_plus_d/365.25);
    fprintf('--------------------------------------------------------------\n')

    % ---------------------------------------------------------------------
    % LaTeX table row
    % ---------------------------------------------------------------------
    breakline = '\\';
    fprintf('%% LaTeX row: free periods in days of %s\n', upper(satellite_str));
    fprintf('%-8s & %10.4f & %10.4f & %10.4f & %10.4f & %10.4f %s\n', ...
        [upper(satellite_str(1)), lower(satellite_str(2:end))], ...
        T_prec_d, T_nut_d, T_lib_d, T_wobble_plus_d, T_wobble_minus_d, breakline);
    fprintf('--------------------------------------------------------------\n')

end