%% TRIBITES
%__________________________________________________________________________
% In this code we estimate the initial conditions for a satellite in a
% Cassini state for the triaxial rotational equations of a rigid body
%__________________________________________________________________________

clear all; close all; % clc

% File to store the compiled function handlehes
fun_file = 'TRIBITES_MATHEMATICA.mat';

% Load the equations of motion from the Mathematica generated MATLAB file
if exist(fun_file, 'file')
    fprintf('  > Loading pre-compiled dynamics from %s...\n', fun_file);
    load(fun_file);
else
    run TRIBITES_MATHEMATICA.m
end

% Print coordinates of the Laplace poles in the ICRF
% table_LaTeX_Laplace_poles()

% --- RUNTIME CONFIGURATION ---
cfg = paper_config();

% Unpack the configuration into the script's workspace
satellite_list      = cfg.satellite_list;
laser_obs           = cfg.laser_obs;

% --- Tag every exported file with the run configuration ---
run_tag(cfg);
fprintf('  > Output tag: %s\n', run_tag());

fit_to_ephemeris    = cfg.fit_to_ephemeris;
has_ocean           = cfg.has_ocean;
new_integration     = cfg.new_integration;
export_flag         = cfg.export_flag;

% USE CONFIGURATION FROM MENU
all_var_names   = cfg.all_var_names;
all_var_labels  = cfg.all_var_labels;
vars_to_correct = cfg.vars_to_correct;
param_mode      = cfg.param_mode;

% Internal flags (Unpacked for script compatibility)
save_integration        = cfg.save_integration;
generate_Laplace_frame  = cfg.generate_Laplace_frame;
integrate_in_ICRF       = cfg.integrate_in_ICRF;
compute_lsfit           = cfg.compute_lsfit;
save_lsfit              = cfg.save_lsfit;




% SATELLITE LIST LOOP
for k_sat = 1:length(satellite_list)

    % Re-instantiate if inside loop for different satellites
    Sat = Satellite.create(satellite_list{k_sat});

    satellite_str = Sat.Name;

    fprintf('  > Current satellite: %s\n', satellite_str);


    % Unpack Satellite Properties for backward compatibility
    planet_str       = Sat.NamePlanet;
    sun_str          = Sat.NameSun;
    ecliptic_equator = Sat.EclipticEquator;
    observer         = Sat.Observer;  % very precarious check carefully

    body_frame_DTM     = Sat.BodyFrameDTM;
    body_frame_Gravity = Sat.BodyFrameGravity;

    %% Units settings
    du2m = 1e3;             % Distance unit in meters    (new unit: 1 km = 10^3 m)
    tu2s = 3600;            % Time unit in seconds       (new unit: 1 hour = 3600 seconds)
    mu2kg = 1e28;           % Mass unit in kg            (new unit: 10^28kg)
    inertia2SI = mu2kg * du2m^2;
    density2SI = (mu2kg/du2m^3);
    viscosity2SI = (du2m^2 / tu2s);

    % 1. Create a units struct
    sim_units.time = tu2s;
    sim_units.mass = mu2kg;
    sim_units.dist = du2m;
    sim_units.inertia = inertia2SI;
    sim_units.density = density2SI;
    sim_units.viscosity = viscosity2SI;

    % Compute the Gravitational constant in the specified units
    Gconst = Gconst_new_units(mu2kg, du2m, tu2s);

    amp_unit   = 'rad';
    phase_unit = 'rad';
    verbose = false;

    % Set target and frame
    frame_I = Sat.FrameI;

    % Units conversions
    year2sec = 365.25 * 24 * 3600;
    year2tu  = year2sec / tu2s;
    day2hour = 24;
    day2tu   = 24 * 3600 / tu2s;
    sec2tu   = 1/tu2s;
    km2m = 1e3;
    cm2m = 1e-2;
    mm2m = 1e-3;
    km2du = km2m / du2m;
    m2du  = 1 / du2m;
    kg2mu = 1 / mu2kg;
    arcsec2deg = 1/3600;

    % Mass and radius
    M_satellite = Sat.MassKg * kg2mu;
    R_satellite = Sat.RadiusKm * km2du;
    M_planet = Sat.MassPlanetKg * kg2mu;
    R_planet = Sat.RadiusPlanetKm * km2du;
    M_sun = Sat.MassSunKg * kg2mu;
    R_sun = Sat.RadiusSunKm * km2du;

    %% Time settings
    % Update local variables
    utc_start = Sat.UtcStart;
    utc_end   = Sat.UtcEnd;

    %Convert UTC time to ephemeris time (ET)

    et_start = cspice_str2et(utc_start);
    et_end   = cspice_str2et(utc_end);

    % dt and max iter
    dt        = cfg.dt_sec * sec2tu; % this has no effect if real observations are used
    max_iter  = cfg.max_iter;

    % Initialize dt time settings and max iterations. If real data is used dt is overwritten by the data

    t0  = cfg.t0_sec * sec2tu;

    n_years_fw = cfg.n_years_fw;
    n_years_bw = cfg.n_years_bw;


    if max_iter == 0
        warning('DC iteration off')
    end

    % Initialize "tsetting"
    ti_start = year2tu * n_years_bw + t0;
    tf_start = year2tu * n_years_fw + t0;

    tspan_fw = t0: dt:tf_start;
    tspan_bw = t0:-dt:ti_start;
    tspan = [flip(tspan_bw),tspan_fw(2:end)];

    tsetting_start = struct();
    tsetting_start.t0 = t0;
    tsetting_start.ti = ti_start;
    tsetting_start.tf = tf_start;
    tsetting_start.dt = dt;


    dt_new = dt;
    n_years_new_fw = et_end   / year2sec + t0;
    n_years_new_bw = et_start / year2sec + t0;

    tf_new = n_years_new_fw * year2tu + t0;
    ti_new = n_years_new_bw * year2tu + t0;

    tspan_new_fw = t0: dt_new:tf_new;
    tspan_new_bw = t0:-dt_new:ti_new;
    tspan_new = [flip(tspan_new_bw),tspan_new_fw(2:end)];


    % tsetting_new = [t0, ti_new, tf_new, dt];

    tsetting_new = struct();
    tsetting_new.t0 = t0;
    tsetting_new.ti = ti_new;
    tsetting_new.tf = tf_new;
    tsetting_new.dt = dt_new; %dt;
    % fprintf('  > dt final integration fixed 2h \n')



    %% AA export settings, see: https://www.aanda.org/for-authors/latex-issues/figures
    % [...] the production office will reduce most figures to fit a
    % one-column format (88 mm). If necessary, figures may extend across the
    % entire page width (max. 180 mm). Intermediate widths with a side caption
    % are also possible (max. 120 mm) [...].

    % 1. Define Plot Settings Structure
    sp = struct(); % Use a short struct name to keep function calls clean

    sp.dim.fontsize        = 8; % pt
    sp.dim.wcm_full        = 18.0;
    sp.dim.wcm_half        = 8.8;
    sp.dim.hcm_half_2      = sp.dim.wcm_half * (191/171); % 1.117 ratio empirically determined
    sp.dim.hcm_half_1      = sp.dim.wcm_half / 2;
    sp.dim.hcm_half_3      = sp.dim.wcm_half / 2 * 3;
    sp.dim.hcm_half_4      = sp.dim.hcm_half_3 * 0.75;
    sp.dim.wcm_quarter     = sp.dim.wcm_half / 2;
    sp.dim.hcm_quarter_sqr = sp.dim.wcm_quarter;

    % --- File Paths ---
    images_subfolder = 'images/';
    if ~isfolder(images_subfolder), mkdir(images_subfolder); end
    sp.file.gamma_tile = fullfile(images_subfolder, sprintf('%s_gamma_tile', satellite_str));
    sp.file.epsilon    = fullfile(images_subfolder, sprintf('%s_epsilon', satellite_str));
    sp.file.snk        = fullfile(images_subfolder, sprintf('%s_snk', satellite_str));
    sp.file.p1p2       = fullfile(images_subfolder, sprintf('%s_p1p2', satellite_str));
    sp.file.lib_tile   = fullfile(images_subfolder, sprintf('%s_lib_tile', satellite_str));

    % --- Formatting Strings ---
    % Auto-capitalize known satellites to save lines of code
    known_bodies = {'io', 'europa', 'ganymede', 'callisto'};
    if ismember(lower(satellite_str), known_bodies)
        sp.str.title = [upper(satellite_str(1)), lower(satellite_str(2:end))];
    else
        sp.str.title = satellite_str;
    end

    %% --- Time Scaling ---
    tspan_y     = tspan / year2tu;
    tspan_d     = tspan / day2tu;
    tspan_y_new = tspan_new / year2tu;
    tspan_d_new = tspan_new / day2tu;

    % --- Aesthetics (Colors & Lines) ---
    c_temp = lines(10);
    % swap yellow (3rd) and green (5th)
    c_temp([3 4], :) = c_temp([4 3], :);
    sp.style.colors = c_temp;


    sp.style.colors(end-1,:) = .9 * [1 1 1]; % light gray
    sp.style.colors(end,:)   = [0 0 0];      % black

    alpha_val = 0.3;      % Transparency
    bg_color  = [1 1 1];  % White background
    sp.style.faint_colors = (1 - alpha_val) * bg_color + alpha_val * sp.style.colors;

    sp.style.lw_main = 1;
    sp.style.lw_sn   = 0.1;

    % --- Plotting Flags ---
    sp.flag.freq_markers    = false;
    sp.flag.show_legend     = false;
    sp.flag.auto_zoom_polar = true;

    sp.flag.plot_lib_spectrum = false;
    sp.flag.plot_bad = false;

    

    %% Orbital Elements (JPL/SSD)
    mean_motion_dd = Sat.MeanMotionDegDay;
    a_mean_km      = Sat.SemiMajorAxisKm;
    vartheta_0     = Sat.Vartheta0;

    mean_motion = deg2rad(mean_motion_dd) / day2tu; % (rad/time_unit = rad/hour)
    sigma_orbit_d = mean_motion * day2tu / (2*pi);
    a_mean = a_mean_km * km2du;                     % dist_unit

    %% Compute an initial guess for the inertia tensor
    I_field_PA = Sat.InertiaTensorGravityKgKm2 * (kg2mu * km2du^2);

    % Rotation from the gravity-model frame to the DTM frame.
    % BodyFrameGravity and BodyFrameDTM are both the IAU cartographic frame of
    % the satellite, so R_DTM2PA is the identity and I_field_PA is diagonal
    % (C21 = S21 = S22 = 0).
    etJ2000 = 0;
    R_DTM2PA = cspice_pxform(Sat.BodyFrameDTM, Sat.BodyFrameGravity, etJ2000);

    % Compute Inertia Tensor in the DTM frame
    I_field = R_DTM2PA' * I_field_PA * R_DTM2PA;

    C22_check = (I_field(2,2)-I_field(1,1))/(4 * M_satellite * R_satellite^2);
    C20_check = ((I_field(2,2) + I_field(1,1) ) / 2 - I_field(3,3)) / (M_satellite * R_satellite^2);

    % --- Principal axes of the inertia tensor ----------------------------
    % Reports where the principal axes sit and supplies the principal
    % moments (eigenvalues) to the free-mode formulas, which assume a
    % diagonal tensor.
    offdiag_I = [I_field(1,2), I_field(1,3), I_field(2,3)];

    [V_pa, D_pa]       = eig((I_field + I_field.')/2);   % symmetrise first
    [pmoments, i_sort] = sort(diag(D_pa), 'ascend');     % A <= B <= C
    V_pa               = V_pa(:, i_sort);
    if det(V_pa) < 0, V_pa(:,3) = -V_pa(:,3); end        % keep it a rotation

    if max(abs(offdiag_I)) > 0
        % angle between the maximum-inertia axis and the frame z-axis
        pa_tilt_rad = acos(min(1, abs(V_pa(3,3))));
        fprintf('\n--- Principal axes vs %s ---\n', Sat.BodyFrameDTM);
        fprintf('  A, B, C          = %.6e  %.6e  %.6e\n', pmoments);
        fprintf('  (B-A)/C          = %.6e\n', (pmoments(2)-pmoments(1))/pmoments(3));
        fprintf('  I12, I13, I23    = %.4e  %.4e  %.4e\n', offdiag_I);
        fprintf('  C-axis tilt      = %.4e rad = %.3f arcmin = %.0f m at the surface\n', ...
                pa_tilt_rad, rad2deg(pa_tilt_rad)*60, pa_tilt_rad * R_satellite * du2m);
        fprintf(['  NOTE: the initial Euler angles come from SPICE %s, so the\n' ...
                 '        integration starts with the frame z-axis along the pole.\n' ...
                 '        A tilt well above the free-wobble level will show up as a\n' ...
                 '        periodic signal at the free-wobble period.\n'], Sat.BodyFrameDTM);
        fprintf('---------------------------------------------\n\n');
        free_mode_moments = pmoments;
    else
        % Diagonal tensor: keep the historical vector bit-for-bit.
        free_mode_moments = diag(I_field_PA);
    end


    if ~strcmp(Sat.BodyFrameDTM, Sat.BodyFrameGravity)
        % R_DTM2PA represents the rotation required to align the two frames.
        [~, angle_rad] = cspice_raxisa(R_DTM2PA);

        % Compute the maximum surface offset (Arc Length)
        % s = r * theta
        radius_m = R_satellite * du2m;
        surface_offset_m = radius_m * angle_rad;

        % Display results
        fprintf('\n--- Frame Alignment Check (%s -> %s) ---\n', Sat.BodyFrameGravity, Sat.BodyFrameDTM);
        fprintf('Angular offset between frames: %.4f degrees\n', rad2deg(angle_rad));
        fprintf('Physical surface offset: %.2f meters\n', surface_offset_m);
        fprintf('--------------------------------------------------\n\n');
    end


    % Rigid body: no liquid layer
    k_damping = 0;

    I_layer1 = I_field;
    I_layer2 = 0*eye(3);
    I_layer3 = 0*eye(3);

    % Flatten 3x3 inertia into 6x1 vector
    p_start = [flatten_inertia(I_layer1); k_damping];


    % --- Tag figure export names (rigid body: no ocean) ---
    ocean_tag = '_no_ocean';
    fn_file = fieldnames(sp.file);
    for k_fn = 1:numel(fn_file)
        sp.file.(fn_file{k_fn}) = [sp.file.(fn_file{k_fn}), ocean_tag];
    end


    %% Love number k_2, h_2 and viscous damping parameter
    k_2 = Sat.k_2; % not present in the EOM
    h_2 = Sat.h_2;

    q_start = h_2;



    %%  Laplace frame relative to the ICRF
    [frame_Laplace, ...
        R_I2K, R_K2I, ...
        i_Laplace, j_Laplace, k_Laplace] ...
        = build_laplace_frame( ...
        satellite_str, ...
        tspan_new, ...
        Sat, ...
        frame_I, observer, ...
        tu2s, du2m, ...
        ecliptic_equator, ...
        generate_Laplace_frame);

    % Select integration frame
    if integrate_in_ICRF
        frame = frame_I;
    else
        frame = frame_Laplace;
        warning('  > Integration will be performed in the satellite Laplace frame')
    end


    %% Free-mode diagnostic options
    % Defaults reproduce the historical synchronous-satellite formulas
    % exactly (resonance = 1, no eccentricity factor, whole-body inertia),
    % so the Galilean-satellite numbers are unchanged.
    free_mode_opts = struct('resonance', 1, 'ecc', 0, 'Cm_over_C', 1);
    if ~isempty(Sat.resonance)
        free_mode_opts.resonance = Sat.resonance;
    end

    %% Compute and display free modes
    [sigma_free_lib_hour, sigma_free_prec_hour, sigma_free_nut_hour, ...
        sigma_free_wobble1_hour, sigma_free_wobble2_hour]  = table_LaTeX_inertia2free_modes(free_mode_moments, mean_motion, satellite_str, p_start, tu2s, free_mode_opts);

    sigma_free_lib_d  = sigma_free_lib_hour  * day2tu;
    sigma_free_prec_d = sigma_free_prec_hour * day2tu;
    sigma_free_nut_d  = sigma_free_nut_hour  * day2tu;
    sigma_free_wobble1_d = sigma_free_wobble1_hour * day2tu;
    sigma_free_wobble2_d = sigma_free_wobble2_hour * day2tu;

    %% --- Extract Physical Parameters ---
    % Extract Gravity Field Coefficients (Degree n=2)
    % Indices: n=2 corresponds to row 3. Order m maps to column m+1.
    % C20: (3,1), C21/S21: (3,2), C22/S22: (3,3)
    C20 = Sat.StokesCnm(3,1);
    C21 = Sat.StokesCnm(3,2);
    S21 = Sat.StokesSnm(3,2);
    C22 = Sat.StokesCnm(3,3);
    S22 = Sat.StokesSnm(3,3);

    % --- Print Rows for LaTeX Table ---
    fprintf('%% --- Copy the lines below into the table body ---\n');


    % Radius Reference
    fprintf('$R_{\\mathrm{s}}$ & \\num{%.1f} & km \\\\ \n', Sat.RadiusKm);

    % Mass
    fprintf('$M_{\\mathrm{s}}$ & \\num{%.4e} & kg \\\\ \n', Sat.MassKg);

    % Gravity Coefficients (Unitless)
    fprintf('$C_{20}$ & \\num{%.4e} & - \\\\ \n', C20);
    fprintf('$C_{21}$ & \\num{%.4e} & - \\\\ \n', C21);
    fprintf('$S_{21}$ & \\num{%.4e} & - \\\\ \n', S21);
    fprintf('$C_{22}$ & \\num{%.4e} & - \\\\ \n', C22);
    fprintf('$S_{22}$ & \\num{%.4e} & - \\\\ \n', S22);

    fprintf('%% ------------------------------------------------\n');


    %% Integrate the dynamics
    %options = odeset('RelTol', 2.5e-14, 'AbsTol', 1e-14);
    options = odeset('RelTol', 1e-10, 'AbsTol', 1e-12);

    r_x1 = @(t)  pos_ephemeris(t,satellite_str,1, tu2s, du2m, frame);
    r_y1 = @(t)  pos_ephemeris(t,satellite_str,2, tu2s, du2m, frame);
    r_z1 = @(t)  pos_ephemeris(t,satellite_str,3, tu2s, du2m, frame);

    r_x2 = @(t)  pos_ephemeris(t,planet_str,1, tu2s, du2m, frame);
    r_y2 = @(t)  pos_ephemeris(t,planet_str,2, tu2s, du2m, frame);
    r_z2 = @(t)  pos_ephemeris(t,planet_str,3, tu2s, du2m, frame);

    r_x3 = @(t)  pos_ephemeris(t,sun_str,1, tu2s, du2m, frame);
    r_y3 = @(t)  pos_ephemeris(t,sun_str,2, tu2s, du2m, frame);
    r_z3 = @(t)  pos_ephemeris(t,sun_str,3, tu2s, du2m, frame);

    v_x1 = @(t)  pos_ephemeris(t,satellite_str,4, tu2s, du2m, frame);
    v_y1 = @(t)  pos_ephemeris(t,satellite_str,5, tu2s, du2m, frame);
    v_z1 = @(t)  pos_ephemeris(t,satellite_str,6, tu2s, du2m, frame);

    v_x2 = @(t)  pos_ephemeris(t,planet_str,4, tu2s, du2m, frame);
    v_y2 = @(t)  pos_ephemeris(t,planet_str,5, tu2s, du2m, frame);
    v_z2 = @(t)  pos_ephemeris(t,planet_str,6, tu2s, du2m, frame);

    v_x3 = @(t)  pos_ephemeris(t,sun_str,4, tu2s, du2m, frame);
    v_y3 = @(t)  pos_ephemeris(t,sun_str,5, tu2s, du2m, frame);
    v_z3 = @(t)  pos_ephemeris(t,sun_str,6, tu2s, du2m, frame);




    % Arguments of the liquid-layer terms of the equations of motion. They
    % multiply a zero inertia in the rigid-body case of the paper.
    get_eph = @(t) body_state_ephemeris(t, Sat, frame, observer, tu2s, du2m);
    select  = @(v, idx) v(idx);
    q1_ocean =  @(t) select(get_eph(t), 1);
    q2_ocean =  @(t) select(get_eph(t), 2);
    q3_ocean =  @(t) select(get_eph(t), 3);
    dq1_ocean = @(t) select(get_eph(t), 4);
    dq2_ocean = @(t) select(get_eph(t), 5);
    dq3_ocean = @(t) select(get_eph(t), 6); %mean_motion;

    %% DEFINE THE TIME PACKER AND STATIC ARGUMENTS (Evaluate all (t) variables here)
    % Group 3: The Static Constants (Strictly grouped)
    vars_const = {...
        M_satellite, M_planet, M_sun, ...
        R_satellite, k_2, mean_motion, Gconst, ...
        I_field(1,1), I_field(2,2), I_field(3,3), I_field(1,2), I_field(1,3), I_field(2,3) ...
        };

    F_fun = @(t,x)    F_fun_long(...
        x(1), x(2), x(3), x(4), x(5), x(6),...
        p_start(1), p_start(2), p_start(3), p_start(4), p_start(5), p_start(6), ...
        p_start(7), q_start(1), ...
        r_x1(t), r_y1(t), r_z1(t), ...
        r_x2(t), r_y2(t), r_z2(t), ...
        r_x3(t), r_y3(t), r_z3(t), ...
        v_x1(t), v_y1(t), v_z1(t), ...
        v_x2(t), v_y2(t), v_z2(t), ...
        v_x3(t), v_y3(t), v_z3(t), ...
        q1_ocean(t), q2_ocean(t), q3_ocean(t), ...
        dq1_ocean(t), dq2_ocean(t), dq3_ocean(t), ...
        vars_const{:});



    %% Initial conditions
    state0_eph = body_state_ephemeris(t0, Sat, frame, observer, tu2s, du2m);
    x0_eph = state0_eph(1:6,1);
    x0_start = x0_eph; % do not move!

    % If initial time is J2000 load Corrected Initial Conditions at J2000 from Satellite Class
    if (t0 == 0) && ~any(isnan(Sat.ICJ2000))
        x0_start = Sat.ICJ2000;
        % Apply rotation to Laplace frame if necessary
        if strcmp(frame, frame_Laplace)
            x0_start = euler_I2B_to_K2B(x0_start, R_K2I);
        end
    end

    % If the initial time is not J2000 integrate up to t0 from the i.c.
    if (t0 ~= 0) && ~any(isnan(Sat.ICJ2000))
        fprintf('  > Computing i.c. integrating forward from J2000 \n')
        [~, x_start_t0] = ode_split(@(t, x) F_fun(t,x), [0,t0], Sat.ICJ2000, options);
        x0_start = x_start_t0(end,:)';
        x0_start(1:3) = wrapTo2Pi(x0_start(1:3));
    end

    x0_start(1:3) = wrapTo2Pi(x0_start(1:3)); %????

    % Integrate
    fprintf('  > Integrating forward from t0 \n')
    [tt, x_start] = ode_split(@(t, x) F_fun(t,x), tsetting_start, x0_start, options);
    euler_start  = x_start(:, 1:3)';
    deuler_start = x_start(:, 4:6)';


    if strcmp(frame, frame_Laplace)
        % Reference resonant state
        dangle_0 = zeros(3,1); % slopes
        angle_0  = zeros(3,1);  % intercepts
        x_vartheta = zeros(length(tspan),3); % fitted signals %3? 12!
        for j = 1:3
            temp = polyfit(tspan, euler_start(j,:), 1);
            dangle_0(j) = temp(1);
            angle_0(j)  = temp(2);
            % Reconstruct fitted resonant state?
            x_vartheta(:,j)   = angle_0(j) + dangle_0(j) * (tspan-t0);
            x_vartheta(:,j+3) =              dangle_0(j);
        end
    else
        %  Reference resonant state
        x_vartheta = vartheta_func(tspan, x0_start, vartheta_0, mean_motion, t0);
    end

    % Libration wrt reference uniform rotation + uniform precession
    x_gamma_start = x_start - x_vartheta;

    %{
    for j = 1:length(euler_start)
        R_B2I(:,:,j) = euler2rotation(euler_start(:,j), 'B2I');
        R_I2B(:,:,j) = euler2rotation(euler_start(:,j), 'I2B');
        omega_start(:,j) = euler2omega(euler_start(:,j),deuler_start(:,j));
    end
    %}

    %% Plot tidal potential map and range
    static_potential_model = plot_tidal_potential_map(tspan, satellite_str, planet_str, sun_str, ...
        euler_start, R_satellite, M_satellite, M_planet, M_sun, h_2, ...
        body_frame_DTM, frame_I, ...
        mu2kg, du2m, tu2s, export_flag);

    %% Least square fit of amplitudes, frequencies

    % Introduce additional frequenciesteat
    if max_iter > 0

        % Synthetic observations as ephemeris state

        fprintf('\n  >  Synthetic observations are integrated state with free frequencies removed \n');
        do_detrend_log = true;
        f_filter = [sigma_free_lib_hour; sigma_free_prec_hour; sigma_free_nut_hour; sigma_free_wobble1_hour; sigma_free_wobble2_hour]; % keep this order or change lsfit_libration_recursive default
        % f_filter = [sigma_free_lib_hour] %; sigma_free_prec_hour; sigma_free_nut_hour; sigma_free_prec_hour; sigma_free_wobble1_hour; sigma_free_wobble2_hour];
        warning('Removing all free frequencies from synthetic observations')

        n_freq_fit = 50;%was 30
        x_gamma_start_detrend = detrend(x_gamma_start);

                        % Preallocate
        AFP_start = cell(1,6);
        AFP_peaks_start = cell(1,6);
        AFP_ls = cell(1,6);
        AFP_ls_free = cell(1,6); % <-- AGGIUNTA QUI (fondamentale)
        x_gamma_rad_lsfit = zeros(size(x_gamma_start));
        x_gamma_rad_lsfit_filter = zeros(size(x_gamma_start));

        % 1. FFT Loop
        for i = 1:6
            if i <= 3
                [AFP_start{i}, AFP_peaks_start{i}] = fft_libration(x_gamma_start_detrend(:,i), dt, n_freq_fit, do_detrend_log);
            else
                [AFP_start{i}, AFP_peaks_start{i}] = fft_libration(x_gamma_start_detrend(:,i), dt, n_freq_fit);
            end
        end

        AFP_guess   = AFP_peaks_start{3};
        AFP_d_guess = AFP_peaks_start{6};

        % NAFF settings (also used later)
        num_iter_residual = 5; %10;
        num_freq_trunc = 40;
        verbose = false;
        nfreq_per_iter = num_freq_trunc;
        max_iter_lsfit = 25;
        

        

        if strcmp(satellite_str, 'callisto')
            poly_guess_degree = 1;
            % max_disc_pct = [2, 10, 0.002, 1, 1];
        else
            poly_guess_degree = 2; % Fit to a polynomial of length poly_guess -1
            % max_disc_pct = [2, 20, 2, 1, 1]; % lib, prec, nut, w-, w+
        end


        poly_guess = zeros(1,poly_guess_degree+1); % e.g., for degree 2 we need 2+1=3 terms: a0 + a1*t + a2*t^2

        % 2. Least Squares Loop
        for i = 1:6
            if i <= 3; guess = AFP_guess; else; guess = AFP_d_guess; end
            % SALVATAGGIO CORRETTO CON {i}
            [AFP_ls{i}, x_gamma_rad_lsfit(:,i), x_gamma_rad_lsfit_filter(:,i), ~, ~, AFP_ls_free{i}] = ...
                lsfit_libration_recursive(x_gamma_start(:,i), guess, tspan, f_filter, verbose, poly_guess);
        end


        % Final calculation
        x_obs = x_vartheta + x_gamma_rad_lsfit_filter;

    
    end


    %% Solve-for parameters mask
    % Create a logical mask (1x14 boolean) for active variables
    mask_solve = ismember(all_var_names, vars_to_correct);
    dim_solve  = sum(mask_solve);

    %% Parameterization projector (identity: no projection)
    TMat = [];

    % Consider mask
    vars_to_consider = setdiff(all_var_names, vars_to_correct);
    mask_consider    = ismember(all_var_names, vars_to_consider); % mask_consider = ~mask_solve;
    dim_consider  = sum(mask_consider);
    fprintf('  > Found %d consider parameters:\n', dim_consider);


    dim_x = length(x0_start); % State vector (phi, theta, psi, dphi, dtheta, dpsi)
    dim_p = length(p_start);  % Inertia parameters (I11, I22, I33, I12, I13, I23, k_damping)
    dim_q = length(q_start);

    % Compute a priori covariance and estimate for x0;
    I_hom = eye(3) * (2/5) * (M_satellite*R_satellite^2);

    % --- A priori sigmas (empty fields = defaults of get_apriori_data) ---
    % Set TRUE when running a C/MR^2 sweep or any recovery test. The a priori
    % MEAN is whatever C_nd you started from, so a tight prior pins the
    % solution there and every run looks like "no recovery" -- for the wrong
    % reason. Loose prior => the data decide, which is what a diagnostic wants.
    apriori_diagnostic_loose = false;

    apriori_opts = struct('sigma_inertia_pmi', [], 'sigma_h2', []);

    if apriori_diagnostic_loose
        apriori_opts.sigma_inertia_pmi = [];   % back to the 100%-of-C default
        fprintf(['  > [DIAGNOSTIC] a priori sigma(I) left loose ' ...
                 '(apriori_diagnostic_loose = true)\n']);
    end
    [P0, P0_solve, P0_consider] = get_apriori_data(mask_solve, mask_consider, all_var_names, I_hom, tu2s, apriori_opts);

    %% Initial state/parameters for DC
    % Initial conditions
    % Combine starting values
    x0pq_start = [x0_start; p_start; q_start];

    x0_guess = x0_start;


    p_guess  = p_start;
    q_guess  = q_start;
    x0pq_guess = [x0_guess; p_guess; q_guess];



    %% Initialize x0, p, q vectors for DC iteration
    if max_iter > 0
        x0_new = x0_guess;
        p_new  = p_guess;
        q_new  = q_guess;
    else
        x0_new = x0_start;
        p_new  = p_start;
        q_new  = q_start;
    end

    x0pq_new = [x0_new; p_new; q_new];

    % Initialization for iterative process
    converged = false;
    % Convergence tolerance on the change in O-C RMS between iterations.
    rms_tol_m = 1e-5;          % historical
    rms_tol = rms_tol_m / du2m;

    rms_OC = Inf;
    iter = 1;

    WMat = 1;

    % Check if we are correcting any inertia parameters (I11...I23)
    inertia_vars = ["I11", "I22", "I33", "I12", "I13", "I23"];
    compute_inertia_partials = any(ismember(vars_to_correct, inertia_vars));



    %% Convergence history initialization
    % Stores per-iteration diagnostics of the convergence of the free modes
    conv_hist = struct();
    conv_hist.x0_all   = NaN(max_iter + 1, 6);        % IC at each iteration
    conv_hist.dx0_norm = NaN(max_iter + 1, 1);        % ||correction|| per iteration
    conv_hist.free_amp = NaN(max_iter + 1, 5, 3);     % free mode amplitudes [lib, prec, nut, w-, w+] (rad)
    conv_hist.free_freq = NaN(max_iter + 1, 5, 3);    % identified free frequencies (day^{-1})
    conv_hist.free_freq_theory = NaN(1, 5);           % theoretical free frequencies (day^{-1})
    conv_hist.rms_OC   = NaN(max_iter + 1, 1);        % RMS O-C per iteration (rad or m)
    
    % =========================================================================
    % INIZIALIZZAZIONE ITERAZIONE 0 E TABELLA PRE-FIT
    % =========================================================================

    conv_hist.x0_all(1, :) = x0_start';   % store the IAU/pre-loop initial conditions

    freq_targets_tu = [sigma_free_lib_hour, sigma_free_prec_hour, sigma_free_nut_hour, ...
                       sigma_free_wobble1_hour, sigma_free_wobble2_hour];
    conv_hist.free_freq_theory = freq_targets_tu;
    
    if exist('AFP_ls_free', 'var')
        for fm = 1:5
            for ang = 1:3
                current_data = [];
                if iscell(AFP_ls_free) && length(AFP_ls_free) >= ang
                    current_data = AFP_ls_free{ang};
                elseif isnumeric(AFP_ls_free)
                    current_data = AFP_ls_free; 
                end
                
                if ~isempty(current_data) && size(current_data, 1) >= 1 && size(current_data, 2) >= 2
                    [~, idx_closest] = min(abs(current_data(:,2) - freq_targets_tu(fm)));
                    conv_hist.free_amp(1, fm, ang)  = current_data(idx_closest, 1);
                    conv_hist.free_freq(1, fm, ang) = current_data(idx_closest, 2);
                else
                    conv_hist.free_amp(1, fm, ang)  = 0;
                    conv_hist.free_freq(1, fm, ang) = NaN;
                end
            end
        end
    end

    fprintf('\n  ╔════════════════════════════════════════════════════════════════════════════════════════════╗\n');
    fprintf('  ║ %-90s ║\n', sprintf('          CONVERGENCE SUMMARY — Iteration  0 / %2d (INITIAL GUESS)', max_iter));
    fprintf('  ╠════════════════════════════════════════════════════════════════════════════════════════════╣\n');
    
    if ~all(isnan(conv_hist.free_amp(1, :)), 'all')
        fprintf('  ║ %-90s ║\n', 'Free Mode Diagnostics (Multi-Angle) - PRE-FIT RESIDUALS');
        fprintf('  ║ %-90s ║\n', sprintf('%-16s  %-6s  %12s  %14s  %14s  %10s', 'Mode', 'Angle', 'Amp (µrad)', 'f_id (h^-1)', 'f_th (h^-1)', 'Disc. (%)'));
        fprintf('  ║ %-90s ║\n', sprintf('%-16s  %-6s  %12s  %14s  %14s  %10s', '----------------', '------', '----------', '--------------', '--------------', '----------'));
        
        fm_names = {'\nu_{f,\psi}', '\nu_{f,\phi}', '\nu_{f,\theta}', '\nu_{f,w-}', '\nu_{f,w+}'};
        ang_names = {'phi', 'theta', 'psi'};
        
        for fm = 1:5
            for ang = 1:3
                amp_urad = conv_hist.free_amp(1, fm, ang) * 1e6;
                f_id     = conv_hist.free_freq(1, fm, ang);
                f_th     = conv_hist.free_freq_theory(fm);
                m_str    = ''; if ang == 1, m_str = fm_names{fm}; end
                
                if ~isnan(f_id) && f_th ~= 0
                    fprintf('  ║ %-90s ║\n', sprintf('%-16s  %-6s  %12.4f  %14.8f  %14.8f  %+10.4f', m_str, ang_names{ang}, amp_urad, f_id, f_th, (f_id - f_th) / f_th * 100));
                else
                    fprintf('  ║ %-90s ║\n', sprintf('%-16s  %-6s  %12.4f  %14s  %14.8f  %10s', m_str, ang_names{ang}, amp_urad, 'n/a', f_th, 'n/a'));
                end
            end
        end
    end
    fprintf('  ╚════════════════════════════════════════════════════════════════════════════════════════════╝\n\n');

    %% Start of DC Loop
    while ~converged && iter <= max_iter
        % Initialize Normal Equations
        LMat = zeros(dim_solve, dim_solve);
        bVec = zeros(dim_solve, 1);

        % Initialize consider matrix (H_x^T * W * H_c)
        L_xc = zeros(dim_solve, dim_consider);

        % Accumulators for RMS (replaces Hi_vec storage)
        sum_yWy        = 0;  % Weighted sum of squares (y' * W * y)
        sum_yy         = 0;  % Raw sum of squares (y' * y) for standard RMS
        n_accepted_obs = 0;  % Count valid observations
        sum_W          = 0;  % Sum of the weights actually applied (Huber)
        edit_mask_iter = false(1, length(tspan));   % which obs passed the edit this iteration

        % DEFINE FUNCTIONS WITH UPDATED p VECTOR (Indicies 1-6) ---
        F_fun =    @(t,x) F_fun_long(...
            x(1), x(2), x(3), x(4), x(5), x(6),...
            p_new(1), p_new(2), p_new(3), p_new(4), p_new(5), p_new(6),...
            p_new(7), q_new(1), ...
            r_x1(t), r_y1(t), r_z1(t), ...
            r_x2(t), r_y2(t), r_z2(t), ...
            r_x3(t), r_y3(t), r_z3(t), ...
            v_x1(t), v_y1(t), v_z1(t), ...
            v_x2(t), v_y2(t), v_z2(t), ...
            v_x3(t), v_y3(t), v_z3(t), ...
            q1_ocean(t), q2_ocean(t), q3_ocean(t), ...
            dq1_ocean(t), dq2_ocean(t), dq3_ocean(t), ...
            vars_const{:});

        Amat_fun = @(t,x) A_fun_long(...
            x(1), x(2), x(3), x(4), x(5), x(6),...
            p_new(1), p_new(2), p_new(3), p_new(4), p_new(5), p_new(6),...
            p_new(7), q_new(1), ...
            r_x1(t), r_y1(t), r_z1(t), ...
            r_x2(t), r_y2(t), r_z2(t), ...
            r_x3(t), r_y3(t), r_z3(t), ...
            v_x1(t), v_y1(t), v_z1(t), ...
            v_x2(t), v_y2(t), v_z2(t), ...
            v_x3(t), v_y3(t), v_z3(t), ...
            q1_ocean(t), q2_ocean(t), q3_ocean(t), ...
            dq1_ocean(t), dq2_ocean(t), dq3_ocean(t), ...
            vars_const{:});

        if compute_inertia_partials
            Bmat_fun = @(t,x) B_fun_long(...
                x(1), x(2), x(3), x(4), x(5), x(6),...
                p_new(1), p_new(2), p_new(3), p_new(4), p_new(5), p_new(6),...
                p_new(7), q_new(1), ...
                r_x1(t), r_y1(t), r_z1(t), ...
                r_x2(t), r_y2(t), r_z2(t), ...
                r_x3(t), r_y3(t), r_z3(t), ...
                v_x1(t), v_y1(t), v_z1(t), ...
                v_x2(t), v_y2(t), v_z2(t), ...
                v_x3(t), v_y3(t), v_z3(t), ...
                q1_ocean(t), q2_ocean(t), q3_ocean(t), ...
                dq1_ocean(t), dq2_ocean(t), dq3_ocean(t), ...
                vars_const{:});
        else
            % Optimization: Return 6x6 matrix to skip integration of parameter STM
            Bmat_fun = @(t,x) zeros(dim_x,dim_p);
        end


        %% STM integration
        % Assumes STM_split returns Phi_xp for the full 6 inertia parameters
        fprintf('  > Integrating STM \n');
        [tt, X_STM, Phi_XX, Phi_XP] = STM_split(tsetting_start, x0_new, p_new, options, F_fun, Amat_fun, Bmat_fun);

        obs_indices_SI = 1:length(tspan);

        N  = length(obs_indices_SI);

        %% OBSERVATIONS LOOP
        % Progress bar
        counter = 0;
        hWaitInner = waitbar(0, sprintf('Iter %d: processing observations...', iter), 'Name', 'Processed observations');
        for nti = obs_indices_SI % 1 : length(tt) %
            counter = counter + 1;
            ti = tt(nti);
            x_ti = X_STM(nti,:);
            Phi_XX_ti(:,:) = Phi_XX(nti, :,:);
            Phi_XP_ti(:,:) = Phi_XP(nti, :,:);

            % ----------------------------
            % OBSERVATIONS: the state vector itself
            % ----------------------------
            K_ti = zeros(dim_x,1);
            Htilde_ti = eye(dim_x);
            G_ti = x_ti;

            % Free frequency filtered state
            O_ti = x_obs(nti,:);

            % --------------------------------------------
            % Residual (Observed - Computed)
            % --------------------------------------------
            y_ti = (O_ti - G_ti);
            y_ti = y_ti(:);

            % It the observations are the state vector you need to wrap to [-pi pi]
            y_ti(1:3) = wrapToPi(y_ti(1:3));


            % --------------------------------------------
            % DYNAMIC SENSITIVITY MATRIX CONSTRUCTION
            % --------------------------------------------
            % Calculate the components for the FULL system (13 columns)
            % Cols 1-6: State (IC), Cols 7-12: Inertia (I11..I23), Col 13: k_damp, Col 14: h2

            % State derivatives (Obs x 6)
            H_ti_X = Htilde_ti * Phi_XX_ti;

            % Inertia derivatives (Obs x 6)
            H_ti_P = Htilde_ti * Phi_XP_ti;

            % Concatenate to form the "Master" H matrix (Obs x 14)
            H_ti_full = [H_ti_X, H_ti_P, K_ti];

            % SLICE: Apply the user's selection mask
            H_ti = H_ti_full(:, mask_solve);

            % Observation weight
            W_ti = WMat;
            sum_W = sum_W + W_ti;

            % Update Lambda with Weight W
            LMat = LMat + (H_ti' * W_ti * H_ti);

            % Update Normal Vector with Weight W
            bVec = bVec + (H_ti' * W_ti * y_ti);

            % Accumulate RMS terms
            % Instead of storing Hi_vec and yi_vec, we accumulate scalars:
            sum_yWy = sum_yWy + y_ti' * W_ti * y_ti; % For Weighted Predicted RMS
            sum_yy  = sum_yy  + y_ti' * y_ti;          % For Raw OC RMS
            n_accepted_obs = n_accepted_obs + 1;

            % Consider H matrix

            % STORE VALUES (Inside loop, before j=j+1)

            % Update inner waitbar every 100 steps (optional to reduce flicker)
            if mod(counter, 100) == 0 || counter == N
                waitbar(counter / length(tt), hWaitInner, sprintf('Iter %d: %d / %d observations', iter, counter, N));
            end

        end

        % Close inner waitbar for this iteration
        close(hWaitInner);



        fprintf('  > Solving linear system without a priori covariance P0')
        % Solve the normal equations
        if isempty(TMat)
            [dx0pq_hat, PMat] = solve_normal_equations_scaled(LMat, bVec);
        else
            [dq, Pq] = solve_normal_equations_scaled(TMat.'*LMat*TMat, ...
                                                     TMat.'*bVec);
            dx0pq_hat = TMat * dq;
            PMat      = TMat * Pq * TMat.';
        end


        % Correlation Matrix (normalized Covariance). This is often easier to interpret than raw covariance. Cor(i,j) = Cov(i,j) / (sigma_i * sigma_j)
        sigmas = sqrt(diag(PMat));
        CorrMat = PMat ./ (sigmas * sigmas');

        %% Consider covariance

        %% Update initial conditions for next iteration
        % 1. Create a zero vector for the full parameter set (size 14)
        correction_full = zeros(length(all_var_names), 1);

        % 2. Map the calculated corrections into their slots
        correction_full(mask_solve) = dx0pq_hat;

        % 3. Update the specific variable groups
        %    Indices 1-6 are State, 7-12 are p(Inertia), 13 is k_damp, 14 is q(h2)
        % In MAIN_TRIBITES.m:
        idx_state = ismember(all_var_names, {'phi', 'theta', 'psi', 'dphi', 'dtheta', 'dpsi'});
        idx_P     = ismember(all_var_names, {'I11', 'I22', 'I33', 'I12', 'I13', 'I23', 'k_damping'});
        idx_Q     = ismember(all_var_names, {'h2'});


        scale_corr = 1;

        x0_new = x0_new + scale_corr * correction_full(idx_state);
        p_new  = p_new  + scale_corr * correction_full(idx_P);
        q_new  = q_new  + scale_corr * correction_full(idx_Q);

        x0pq_new = [x0_new; p_new; q_new];


        % --- Convergence history: store updated IC and correction norm ---
        conv_hist.x0_all(iter + 1, :) = x0_new';
        conv_hist.dx0_norm(iter + 1)  = norm(scale_corr * correction_full(idx_state));

        % COMPUTE RMS O-C and prediction of RMS after correction
        l_total_obs    = length(tt) * length(G_ti);
        l_accepted_obs = n_accepted_obs * length(G_ti);
        if n_accepted_obs > 0
            % RMS O-C (Pre-fit, raw residuals, unweighted)
            rms_OC_old = rms_OC;
            rms_OC = sqrt(sum_yy / l_accepted_obs);
            rms_OC_m = rms_OC * du2m;

            % RMS O-C (Pre-fit, raw residuals, unweighted, dimensionelss)
            rms_OC_weighted = sqrt(sum_yWy / l_accepted_obs);
            rms_OC_weighted_m = rms_OC_weighted * du2m;


            % RMS lredicted (Post-fit, weighted)
            % Formula: J = y'Wy - 2*x'*N + x'*L*x
            sum_sq_weighted_post = sum_yWy ...
                - 2 * dx0pq_hat' * bVec ...
                + dx0pq_hat' * LMat * dx0pq_hat;

            rms_pred_weighted = sqrt(sum_sq_weighted_post / l_accepted_obs);

            % Un-weight with the weight actually applied
            W_eff = WMat;
            rms_pred_unweighted = rms_pred_weighted / sqrt(W_eff);

            fprintf('  > Observations used: %d of %d \n', l_accepted_obs, l_total_obs);
        else
            warning('  > No observations survived the filter.');
            rms_OC = NaN;
        end

        % Convergence check
        rms_change = abs(rms_OC - rms_OC_old);
        rms_change_m = rms_change * du2m;

        fprintf('  > RMS change: %.2e m \n', rms_change_m);

        % --- Convergence history: store RMS ---
        conv_hist.rms_OC(iter + 1) = rms_OC;

        %% PRINT CORRECTION RESULTS
        % Note: Assuming p_start is your "True" and x0_start is your "True"
        P_pack   = {p_new,  p_start, p_guess};
        X_pack   = {x0_new, x0_start, x0_guess};
        h2_pack  = {q_new,  q_start,   q_guess};
        rms_pack = [rms_OC, rms_pred_unweighted];

        % 3. Call the function
        print_iter_stats(iter, rms_pack, P_pack, X_pack, h2_pack, laser_obs, sim_units);




        %% Update synthetic observation, built from the integrated e.o.m. by removing the free frequency from the least square fit
        F_fun =    @(t,x) F_fun_long(...
            x(1), x(2), x(3), x(4), x(5), x(6),...
            p_new(1), p_new(2), p_new(3), p_new(4), p_new(5), p_new(6),...
            p_new(7), q_start(1), ...
            r_x1(t), r_y1(t), r_z1(t), ...
            r_x2(t), r_y2(t), r_z2(t), ...
            r_x3(t), r_y3(t), r_z3(t), ...
            v_x1(t), v_y1(t), v_z1(t), ...
            v_x2(t), v_y2(t), v_z2(t), ...
            v_x3(t), v_y3(t), v_z3(t), ...
            q1_ocean(t), q2_ocean(t), q3_ocean(t), ...
            dq1_ocean(t), dq2_ocean(t), dq3_ocean(t), ...
            vars_const{:});

        [~, x_it] = ode_split(@(t, x) F_fun(t,x), tsetting_start, x0_new, options);

        % Libration wrt reference uniform rotation
        x_gamma_it = x_it - x_vartheta;


        % Preallocate cell array to catch outputs
        AFP_ls      = cell(1,6);
        AFP_ls_free = cell(1,6);

        % Streamlined 6-dimension fit
        
        for i = 1:6
            if i <= 3; guess = AFP_guess; else; guess = AFP_d_guess; end

            [AFP_ls{i}, x_gamma_rad_lsfit(:,i), x_gamma_rad_lsfit_filter(:,i), ~, ~, AFP_ls_free{i}] = ...
                lsfit_libration_recursive(x_gamma_it(:,i), guess, tspan, f_filter, verbose, poly_guess);
        end

        x_obs = x_vartheta + x_gamma_rad_lsfit_filter;
        warning('observations are updated at each iteration')

        %% --- Convergence history: extract free mode amplitudes and frequencies ---
        % Theoretical free frequencies (day^{-1}) from linearized eigenvalues
        freq_targets_tu = [sigma_free_lib_hour, sigma_free_prec_hour, sigma_free_nut_hour, ...
                          sigma_free_wobble1_hour, sigma_free_wobble2_hour];

        % Estrazione sicura post-fit
        for fm = 1:5
            for ang = 1:3
                current_data = [];
                if iscell(AFP_ls_free) && length(AFP_ls_free) >= ang
                    current_data = AFP_ls_free{ang};
                elseif isnumeric(AFP_ls_free)
                    current_data = AFP_ls_free; 
                end
                
                if ~isempty(current_data) && size(current_data, 1) >= 1 && size(current_data, 2) >= 2
                    [~, idx_closest] = min(abs(current_data(:,2) - freq_targets_tu(fm)));
                    conv_hist.free_amp(iter + 1, fm, ang)  = current_data(idx_closest, 1);
                    conv_hist.free_freq(iter + 1, fm, ang) = current_data(idx_closest, 2);
                else
                    conv_hist.free_amp(iter + 1, fm, ang)  = 0;
                    conv_hist.free_freq(iter + 1, fm, ang) = NaN;
                end
            end
        end

        % Store theoretical frequencies once (same every iteration)
        conv_hist.free_freq_theory = freq_targets_tu;

        
        %% CONVERGENCE PLOTS E TABELLA LATEX
        iter_cutoff = iter;
        fig_conv = plot_convergence_history(conv_hist, max_iter, satellite_str, tu2s, laser_obs, fit_to_ephemeris, sp, export_flag, images_subfolder, iter_cutoff);

        


        %% CONVERGENCE TABLE (printed at every iteration)
        fprintf('\n');
        fprintf('  ╔════════════════════════════════════════════════════════════════════════════════════════════╗\n');
        
        str_title = sprintf('          CONVERGENCE SUMMARY — Iteration %2d / %2d', iter, max_iter);
        fprintf('  ║ %-90s ║\n', str_title);
        
        fprintf('  ╠════════════════════════════════════════════════════════════════════════════════════════════╣\n');
        
        fprintf('  ║ %-90s ║\n', 'Initial Conditions (angles in rad, rates in rad/s)');
        
        str_hdr1 = sprintf('%-10s  %14s  %14s  %14s', '', 'IAU (iter 0)', sprintf('iter %d', iter), 'delta');
        fprintf('  ║ %-90s ║\n', str_hdr1);
        
        ic_names_print = {'phi_0','theta_0','psi_0','dphi_0','dtheta_0','dpsi_0'};
        cu2print = [1 1 1 1/tu2s 1/tu2s 1/tu2s];
        for vi = 1:6
            v0   = conv_hist.x0_all(1,   vi) * cu2print(vi);
            vcur = conv_hist.x0_all(iter+1, vi) * cu2print(vi);
            dv   = (vcur - v0);
            str_ic = sprintf('%-10s  %14.8f  %14.8f  %+14.4e', ic_names_print{vi}, v0, vcur, dv);
            fprintf('  ║ %-90s ║\n', str_ic);
        end
        
        fprintf('  ╠════════════════════════════════════════════════════════════════════════════════════════════╣\n');
        
        % Controllo di sicurezza a prova di bomba per la matrice 3D (LEGGE ITER + 1)
        has_free_data = ~laser_obs && ~fit_to_ephemeris && ~all(isnan(conv_hist.free_amp(iter + 1, :)), 'all');
        
        if has_free_data
            fprintf('  ║ %-90s ║\n', 'Free Mode Diagnostics (Multi-Angle)');
            
            % CORRETTO: Unità di misura passate da h^-1 a h^-1
            str_fm_hdr = sprintf('%-16s  %-6s  %12s  %14s  %14s  %10s', ...
                'Mode', 'Angle', 'Amp (µrad)', 'f_id (h^-1)', 'f_th (h^-1)', 'Disc. (%)');
            fprintf('  ║ %-90s ║\n', str_fm_hdr);
            
            str_fm_sep = sprintf('%-16s  %-6s  %12s  %14s  %14s  %10s', ...
                '----------------', '------', '----------', '--------------', '--------------', '----------');
            fprintf('  ║ %-90s ║\n', str_fm_sep);
            
            fm_names = {'\nu_{f,\psi}', '\nu_{f,\phi}', '\nu_{f,\theta}', '\nu_{f,w-}', '\nu_{f,w+}'};
            ang_names = {'phi', 'theta', 'psi'};
            
            for fm = 1:5
                for ang = 1:3
                    % LEGGE DA ITER + 1
                    amp_urad = conv_hist.free_amp(iter + 1, fm, ang) * 1e6;
                    f_id     = conv_hist.free_freq(iter + 1, fm, ang);
                    f_th     = conv_hist.free_freq_theory(fm);
                    
                    % Stampa il nome del modo solo per la prima riga (phi) per mantenere la tabella pulita
                    if ang == 1
                        m_str = fm_names{fm};
                    else
                        m_str = '';
                    end
                    
                    if ~isnan(f_id) && f_th ~= 0
                        disc_pct = (f_id - f_th) / f_th * 100;
                        str_fm = sprintf('%-16s  %-6s  %12.4f  %14.8f  %14.8f  %+10.4f', ...
                            m_str, ang_names{ang}, amp_urad, f_id, f_th, disc_pct);
                    else
                        str_fm = sprintf('%-16s  %-6s  %12.4f  %14s  %14.8f  %10s', ...
                            m_str, ang_names{ang}, amp_urad, 'n/a', f_th, 'n/a');
                    end
                    fprintf('  ║ %-90s ║\n', str_fm);
                end
            end
            fprintf('  ╠════════════════════════════════════════════════════════════════════════════════════════════╣\n');
        end
        
        str_footer = sprintf('RMS O-C = %10.4e rad    ||dx0|| = %10.4e rad', rms_OC, conv_hist.dx0_norm(iter + 1));
        fprintf('  ║ %-90s ║\n', str_footer);
        fprintf('  ╚════════════════════════════════════════════════════════════════════════════════════════════╝\n\n');



        % Increment the iteration counter
        iter = iter + 1;


        % Plot covariance/correlation matrix
        plot_correlation_matrix(CorrMat, satellite_str, export_flag, mask_solve, all_var_labels, sp);

        % Print uncertainties
        x0pq_new   = [x0_new; p_new; q_new];
        x0pq_start = [x0_start; p_start; q_start];




    end % end DC while loop

   
    


    %% POST DC LOOP
    fprintf('  > Post DC loop \n')
    if new_integration

        if max_iter >= 1
            damp_backwards = true;
            warning('Care with the sign of the damping coeff. when integrating backwards! Not physically consistent but needed to damp the i.c.')
        else
            damp_backwards = false;
        end

        %{
        % Integrate backwards with damping, then forward to get the 
        % zero free libration i.c. (although in theory the DC alone should suffice)
        if damp_backwards 

            P_damp_bw = 1e.7;
            F_fun = @(t,x)  F_fun_long(...
                x(1), x(2), x(3), x(4), x(5), x(6),...
                p_start(1), p_start(2), p_start(3), p_start(4), p_start(5), p_start(6),...
                sign(t-t0) * P_damp_bw, q_start(1), ...
                r_x1(t), r_y1(t), r_z1(t), ...
                r_x2(t), r_y2(t), r_z2(t), ...
                r_x3(t), r_y3(t), r_z3(t), ...
                v_x1(t), v_y1(t), v_z1(t), ...
                v_x2(t), v_y2(t), v_z2(t), ...
                v_x3(t), v_y3(t), v_z3(t), ...
                q1_ocean(t), q2_ocean(t), q3_ocean(t), dq1_ocean(t), dq2_ocean(t), dq3_ocean(t), ...
                vars_const{:});
        
            [tspan_damp, X_damp] = ode45(@(t, x) F_fun(t,x), [t0:-dt:ti_new, ti_new], X0_new, options);
            X_ti = X_damp(end,:);

            F_fun = @(t,x)  F_fun_long(...
                x(1), x(2), x(3), x(4), x(5), x(6),...
                p_start(1), p_start(2), p_start(3), p_start(4), p_start(5), p_start(6),...
                P_damp_bw, q_start(1), ...
                r_x1(t), r_y1(t), r_z1(t), ...
                r_x2(t), r_y2(t), r_z2(t), ...
                r_x3(t), r_y3(t), r_z3(t), ...
                v_x1(t), v_y1(t), v_z1(t), ...
                v_x2(t), v_y2(t), v_z2(t), ...
                v_x3(t), v_y3(t), v_z3(t), ...
                q1_ocean(t), q2_ocean(t), q3_ocean(t), dq1_ocean(t), dq2_ocean(t), dq3_ocean(t), ...
                vars_const{:});
          
            [tspan_rev, X_rev] = ode45(@(t, x) F_fun(t,x), [ti_new:dt:t0, t0], X_ti, options);
            X0_new = X_rev(end,:);

        end
        %}


        % Integrate with the corrected initial conditions and parameters
        fprintf('  > Integrate with the corrected initial conditions (x0) and parameters (p, q) \n')
        F_fun = @(t,x)  F_fun_long(...
            x(1), x(2), x(3), x(4), x(5), x(6),...
            p_new(1), p_new(2), p_new(3), p_new(4), p_new(5), p_new(6),...
            p_new(7), q_new(1), ...
            r_x1(t), r_y1(t), r_z1(t), ...
            r_x2(t), r_y2(t), r_z2(t), ...
            r_x3(t), r_y3(t), r_z3(t), ...
            v_x1(t), v_y1(t), v_z1(t), ...
            v_x2(t), v_y2(t), v_z2(t), ...
            v_x3(t), v_y3(t), v_z3(t), ...
            q1_ocean(t), q2_ocean(t), q3_ocean(t), dq1_ocean(t), dq2_ocean(t), dq3_ocean(t), ...
            vars_const{:});

        [tspan_new, X_new] = ode_split(@(t, x) F_fun(t,x), tsetting_new, x0_new, options);

        % To fit spectrum with free modes starting from IAU initial conditions
        F_fun_bad = @(t,x)  F_fun_long(...
            x(1), x(2), x(3), x(4), x(5), x(6),...
            p_new(1), p_new(2), p_new(3), p_new(4), p_new(5), p_new(6),...
            p_new(7), q_new(1), ...
            r_x1(t), r_y1(t), r_z1(t), ...
            r_x2(t), r_y2(t), r_z2(t), ...
            r_x3(t), r_y3(t), r_z3(t), ...
            v_x1(t), v_y1(t), v_z1(t), ...
            v_x2(t), v_y2(t), v_z2(t), ...
            v_x3(t), v_y3(t), v_z3(t), ...
            q1_ocean(t), q2_ocean(t), q3_ocean(t), dq1_ocean(t), dq2_ocean(t), dq3_ocean(t), ...
            vars_const{:});

        [~, X_bad] = ode_split(@(t, x) F_fun_bad(t,x), tsetting_new, x0_eph, options);

        %{
        if save_integration
            if has_ocean
                ocean_str = '_ocean';
            else
                ocean_str = '';
            end
            save(fullfile(sprintf('X_%s%s.mat', satellite_str, ocean_str)), 'X_new', 'X_bad', 'x0_new', 'tspan_new', 'dt', 'k_damping', 'I_layer1', 'I_layer2', 'I_field');
        end
        %}

    else

        load(sprintf('X_%s.mat', satellite_str))
        fprintf('  > Loading pre-integrated solution from corrected i.c.')

    end % load or integrate

    % Extract the solutions for omega and R from the state vector
    euler_new  = X_new(:, 1:3)';
    deuler_new = X_new(:, 4:6)';

    if strcmp(frame, frame_Laplace)
        % Reference resonant state
        dangle_0 = zeros(3,1); % slopes
        angle_0  = zeros(3,1);  % intercepts
        X_vartheta_new = zeros(length(tspan_new),3); % fitted signals
        for j = 1:3
            temp = polyfit(tspan_new, euler_new(j,:), 1);
            dangle_0(j) = temp(1);
            angle_0(j)  = temp(2);
            X_vartheta_new(:,j)   = angle_0(j) + dangle_0(j) * (tspan_new-t0);
            X_vartheta_new(:,j+3) =              dangle_0(j);
        end
    else
        % Extract libration relative to Reference resonant state
        if isnan(vartheta_0)
            vartheta_0 = x0_start(3); %is this whole vartheta_func necessary? .-.
        end
        X_vartheta_new = vartheta_func(tspan_new, x0_start, vartheta_0, mean_motion, t0);  warning('CHECK! X_new starts from x0_start')
    end

    X_gamma_new = X_new(:,1:6) - X_vartheta_new;


    %% Spectral analysis of the Euler angles
    n_freq_fit = 30; warning("number of fitted frequencies changed")
    do_detrend_log = true;

    % Compute FFT spectrum of Euler angles librations, for plot and initial guess of lsfit
    warning('detrend used before FFT')
    [AFP_1, AFP_peaks_1] = fft_libration(detrend(X_gamma_new(:,1)), dt, n_freq_fit, do_detrend_log);
    [AFP_2, AFP_peaks_2] = fft_libration(detrend(X_gamma_new(:,2)), dt, n_freq_fit, do_detrend_log);
    [AFP_3, AFP_peaks_3] = fft_libration(detrend(X_gamma_new(:,3)), dt, n_freq_fit, do_detrend_log);
    [AFP_4, AFP_peaks_4] = fft_libration(detrend(X_gamma_new(:,4)), dt, n_freq_fit);
    [AFP_5, AFP_peaks_5] = fft_libration(detrend(X_gamma_new(:,5)), dt, n_freq_fit);
    [AFP_6, AFP_peaks_6] = fft_libration(detrend(X_gamma_new(:,6)), dt, n_freq_fit);


    % from IAU i.c.
    X_gamma_bad = X_bad(:, 1:6) - X_vartheta_new;

    [AFP_1_bad, AFP_peaks_1_bad] = fft_libration(detrend(X_gamma_bad(:,1)), dt, n_freq_fit, do_detrend_log);
    [AFP_2_bad, AFP_peaks_2_bad] = fft_libration(detrend(X_gamma_bad(:,2)), dt, n_freq_fit, do_detrend_log);
    [AFP_3_bad, AFP_peaks_3_bad] = fft_libration(detrend(X_gamma_bad(:,3)), dt, n_freq_fit, do_detrend_log);
    % [AFP_4_bad, ~] = fft_libration(detrend(X_gamma_bad(:,4)), Fs, n_freq_fit);
    % [AFP_5_bad, ~] = fft_libration(detrend(X_gamma_bad(:,5)), Fs, n_freq_fit);
    % [AFP_6_bad, ~] = fft_libration(detrend(X_gamma_bad(:,6)), Fs, n_freq_fit);


    %% Obliquity and Laplace plane
    % Compute inertial orientation (J2000) of the body-fixed z axis (spin axis): R_start * ẑ
    R0_new = euler2rotation(euler_new(:,1));
    z_unit_vec = [0; 0; 1];
    s0 = R0_new * z_unit_vec;

    epsilon_start = zeros(length(tspan_new),1);
    epsilon_new = zeros(length(tspan_new),1);
    epsilon_baland = zeros(length(tspan_new),1);
    incl_eph_Laplace = zeros(length(tspan_new),1);
    thetaprime_eph_Laplace = zeros(length(tspan_new),1);
    Omega_eph_K = zeros(length(tspan_new),1);
    argperi_eph_K = zeros(length(tspan_new),1);
    varpi_eph_K = zeros(length(tspan_new),1);
    u_eph_K = zeros(length(tspan_new),1);
    eccentricity = zeros(length(tspan_new),1);

    s_new = zeros(length(tspan_new),3);
    n_eph = zeros(length(tspan_new),3);

    % epsilon_IAU = zeros(length(tspan_new),1);
    % s_IAU = zeros(length(tspan_new),3);

    

    if strcmp(frame, frame_Laplace)
        i_curr_frame = [1; 0; 0];
        j_curr_frame = [0; 1; 0];
        k_curr_frame = z_unit_vec;
    else
        i_curr_frame = i_Laplace(:);
        j_curr_frame = j_Laplace(:);
        k_curr_frame = k_Laplace(:);
    end

    state_eph = body_state_ephemeris(tspan_new, Sat, frame, observer, tu2s, du2m);

    for j = 1:length(tspan_new)
        ti = tspan_new(j);

        r_ti = state_eph(7:9,j);
        v_ti = state_eph(10:12,j);

        % Orbit normal
        h_ti = cross(r_ti, v_ti);
        n_ti = h_ti / norm(h_ti);
        n_eph(j,:) = n_ti;

        % Spin axis in J2000 computed as the angular velocity unit vector in the inertial frame
        R_new = euler2rotation(euler_new(:,j));
        s_ti = R_new * euler2omega(euler_new(:,j),deuler_new(:,j));  %s_ti = R_new * z_unit_vec;
        s_new(j,:) = s_ti / norm(s_ti);

        % --- Obliquity ---
        epsilon_new(j) = acos(dot(s_new(j,:), n_ti));

        % ---Compute longitude of ascending node of Laplace frame ---
        N_ti = cross(k_curr_frame, n_ti);
        N_ti = N_ti / norm(N_ti); % Node vector (pointing toward ascending node)
        % Omega_eph_K(j) = atan2(N_ti(2), N_ti(1)); % CHECK THIS THING
        Omega_eph_K(j) = atan2(dot(N_ti, j_curr_frame), dot(N_ti, i_curr_frame)); %??

        % --- Compute argument of latitude ---
        cos_u = dot(N_ti, r_ti)/ ( norm(N_ti) * norm(r_ti) );
        sin_u = dot(cross(N_ti, r_ti), n_ti) / ( norm(N_ti) * norm(n_ti) * norm(r_ti) );  % orbit normal defines rotation direction
        u_eph_K(j) = atan2(sin_u, cos_u);

        % ---- Inclination of orbital plane to laplace frame ---
        incl_eph_Laplace(j)       = acos(dot(n_eph(j,:), k_curr_frame));
        thetaprime_eph_Laplace(j) = acos(dot(s_new(j,:), k_curr_frame));

        % --- Argument of pericenter computation ---
        % Compute eccentricity vector
        mu = Gconst * M_planet; % Gravitational parameter of central body
        e_vec =  (cross(v_ti, h_ti) / mu) - (r_ti / norm(r_ti));
        eccentricity(j) = norm(e_vec);
        e_vec = e_vec / norm(e_vec); % normalize for atan2

        %{
            % Check eccentricity too small
            ecc_tol = 2e-4;
            if eccentricity(j) < ecc_tol && j > 1
                argperi_eph_K(j) = argperi_eph_K(j-1);
            else 
            end
        %}
        % Argument of pericenter ω = angle between N and e (in plane)
        % cos_argperi = dot(N_ti, e_vec);
        % sin_argperi = dot(cross(N_ti, e_vec), n_ti);
        % argperi_eph_K(j) = atan2(sin_argperi, cos_argperi);
        e_cmplx = e_vec(1) + 1i * e_vec(2);            % or project on orbital plane
        argperi_eph_K(j) = angle(e_cmplx);  % only if you still want omega separately


        varpi_eph_K(j) = argperi_eph_K(j) + Omega_eph_K(j);

    end

    % Make longitudes continuous % [u_eph_K, coeff_fit] = polyfit_wrap(tspan_new, u_eph_K); warning('Linear argument of latitude');
    unwrap_tol = pi ;
    u_eph_K = unwrap(u_eph_K, unwrap_tol);
    Omega_eph_K = unwrap(Omega_eph_K, unwrap_tol);
    argperi_eph_K = unwrap(argperi_eph_K, unwrap_tol);

    lambda_eph_K = u_eph_K + Omega_eph_K;
    varpi_eph_K = argperi_eph_K + Omega_eph_K;

    %varpi_eph_K = unwrap(varpi_eph_K, unwrap_tol);

    % FFT of obliquity and inclination
    [AFP_eps, AFP_peaks_eps] = fft_libration(detrend(epsilon_new), dt, n_freq_fit);
    [AFP_inc, AFP_peaks_inc] = fft_libration(detrend(incl_eph_Laplace), dt, n_freq_fit);

    % Eccentricity plot
    % figure
    % plot(tspan_new, eccentricity);

    % Plot varpi etx
    % figure
    % hold on
    % plot(tspan_new, varpi_eph_K, 'k')
    % plot(tspan_new, Omega_eph_K, 'r')
    % plot(tspan_new, argperi_eph_K, 'b')


    %% Angles from K to B (instead of I to B)
    % \theta and \psi  (K2B)
    if strcmp(frame, frame_Laplace)
        X_K2B = X_new;
        X_K2B_bad = X_bad;
    else
        X_I2B = X_new;
        X_K2B = euler_I2B_to_K2B(X_I2B, R_K2I);

        % w/o correction from IAU i.c.
        X_I2B_bad = X_bad;
        X_K2B_bad = euler_I2B_to_K2B(X_I2B_bad, R_K2I);
    end

    % Choose what to compare in the plots with a faint color, ephemerides or guess i.c.


    % Spin axis (angular velocity) and angular momentum in the body fixed frame
    omega_B = euler2omega(X_K2B(:,1:6));
    for j = 1:length(X_K2B)
        R_B2I = euler2rotation(X_K2B(j,1:3), 'B2I');
        I_omega_B(:,j) = (I_field * omega_B(:,j));
        I_omega_K(:,j) = R_B2I * I_omega_B(:,j);
    end


    %{
        % Plot angular momentum, and angular velocities
        figure
        hold on
        %plot(I_omega_B(1,:), I_omega_B(2,:));
        %plot(omega_B(1,:), omega_B(2,:));
        plot(I_omega_K(1,:), I_omega_K(2,:));
    %}


    % Rates of rotation/precession
    [sigma_phi_linear_h, sigma_psi_linear_h, sigma_Omega_linear_h, ...
        sigma_u_linear_h, sigma_varpi_linear_h, sigma_lambda_linear_h] = ...
        table_LaTeX_orbital(tspan_new, X_K2B, Omega_eph_K, u_eph_K, varpi_eph_K, lambda_eph_K, satellite_str,tu2s);
    if strcmp(satellite_str, 'ganymede')
        warning('argument of pericenter is ill defined past ~2100 due to small eccentricity, precession of pericenter may be inaccurate')
    end

    % Other prints
    % \theta^\prime
    theta_prime = X_K2B(:,2);
    iota = mean(theta_prime);

    theta_prime_bad = X_K2B_bad(:,2);
    iota_bad = mean(theta_prime);

    % Useful prints:
    fprintf('\\iota = %.5e rad = %.5f deg \n', iota, rad2deg(iota));

    fprintf('(min,max) obliquity (\\epsilon) = (%.5e, %.5e) rad = (%.5f, %.5f) deg \n',...
        min(epsilon_new), max(epsilon_new), rad2deg(min(epsilon_new)), rad2deg(max(epsilon_new)));

    fprintf('(min,max) orbital inclination (i) = (%.5e, %.5e) rad = (%.5f, %.5f) deg \n',...
        min(incl_eph_Laplace), max(incl_eph_Laplace), rad2deg(min(incl_eph_Laplace)), rad2deg(max(incl_eph_Laplace)));


    %% ============================================================
    %  MEAN ELEMENTS AND MEAN OBLIQUITY
    %  Mean elements u_bar, Omega_bar and mean inclination iota (table of
    %  mean elements in the appendix of the paper). u_bar and Omega_bar are
    %  the straight lines that euler2libration.m subtracts
    %  (Omega - detrend(Omega), u - detrend(u)), referred to the Laplace
    %  frame of the satellite, with t in days from J2000 TDB.
    %  Appends one line per run to mean_elements.txt. Guarded so it can
    %  never break a run.
    % ============================================================
    try
        me_t_day = tspan_new(:) * tu2s / 86400;             % days from J2000 TDB
        me_pO    = polyfit(me_t_day, Omega_eph_K(:), 1);   % [rate (rad/day), value at J2000 (rad)]
        me_pU    = polyfit(me_t_day, u_eph_K(:),     1);

        me_Omega0 = mod(rad2deg(me_pO(2)), 360);           % deg
        me_dOmega = rad2deg(me_pO(1));                     % deg/day
        me_u0     = mod(rad2deg(me_pU(2)), 360);           % deg
        me_du     = rad2deg(me_pU(1));                     % deg/day
        me_iota   = rad2deg(iota);                           % deg
        me_eps    = rad2deg([mean(epsilon_new), min(epsilon_new), max(epsilon_new)]);  % deg
        me_span   = (me_t_day(end) - me_t_day(1)) / 365.25;                       % yr

        fprintf('\n================ MEAN ELEMENTS : %s ================\n', upper(char(satellite_str)));
        fprintf('  Laplace frame, t in days from J2000 TDB, span %.1f yr\n', me_span);
        fprintf('  Omega_bar = %13.8f deg %+.10f deg/day * t\n', me_Omega0, me_dOmega);
        fprintf('  u_bar     = %13.8f deg %+.10f deg/day * t\n', me_u0,     me_du);
        fprintf('  iota      = %.6f deg\n', me_iota);
        fprintf('  <epsilon> = %.6f deg   (min %.6f, max %.6f deg)\n', me_eps);
        fprintf(['  LaTeX: (\\SI{%.8f}{\\degree}, \\SI{%.10f}{\\degree\\per\\day}, ' ...
                 '\\SI{%.8f}{\\degree}, \\SI{%.10f}{\\degree\\per\\day}) for %s\n'], ...
                me_Omega0, me_dOmega, me_u0, me_du, char(satellite_str));

        me_log   = 'mean_elements.txt';
        me_isnew = ~isfile(me_log);
        me_fid   = fopen(me_log, 'a');
        if me_isnew
            fprintf(me_fid, '%% Laplace frame; t in days from J2000 TDB; angles in deg, rates in deg/day\n');
            fprintf(me_fid, '%% %-16s %-9s %7s %13s %15s %13s %15s %10s %10s %10s %10s\n', ...
                'written', 'satellite', 'span_yr', 'Omega0', 'dOmega', 'u0', 'du', ...
                'iota', 'eps_mean', 'eps_min', 'eps_max');
        end
        fprintf(me_fid, '  %-16s %-9s %7.1f %13.8f %15.10f %13.8f %15.10f %10.6f %10.6f %10.6f %10.6f\n', ...
            datestr(now, 'yyyy-mm-dd_HH:MM'), char(satellite_str), me_span, ...
            me_Omega0, me_dOmega, me_u0, me_du, me_iota, me_eps);
        fclose(me_fid);
        fprintf('  logged to %s\n\n', me_log);
    catch ME_mean
        fprintf(2, '  [mean elements report skipped: %s]\n', ME_mean.message);
    end


    %% Extract libration parameters and FFT ift
    resonance = Sat.resonance;

    do_detrend_log = true;
    min_peak_prominence = 1e-4;  %1e-3
    min_period_diff     = 0.01;  %0.1

    % According to Eckhardt 1981
    [rho_lib, Isigma_lib, tau_lib] = euler2libration(X_K2B, Omega_eph_K, u_eph_K, resonance);

    [AFP_rho, AFP_peaks_rho]       = fft_libration(rho_lib,    dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
    [AFP_Isigma, AFP_peaks_Isigma] = fft_libration(Isigma_lib, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
    [AFP_tau, AFP_peaks_tau]       = fft_libration(tau_lib,    dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);

    % Librations from IAU i.c. with no corrections
    [rho_lib_bad, Isigma_lib_bad, tau_lib_bad] = euler2libration(X_K2B_bad, Omega_eph_K, u_eph_K, resonance);

    [AFP_rho_bad, AFP_peaks_rho_bad]       = fft_libration(rho_lib_bad,    dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
    [AFP_Isigma_bad, AFP_peaks_Isigma_bad] = fft_libration(Isigma_lib_bad, dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
    [AFP_tau_bad, AFP_peaks_tau_bad]       = fft_libration(tau_lib_bad,    dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);

    % Spectra of linear part of Omega and lambda
    [AFP_Omega, AFP_peaks_Omega]   = fft_libration(detrend(Omega_eph_K), dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);
    [AFP_lambda, AFP_peaks_lambda] = fft_libration(detrend(u_eph_K),     dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff);  

    %% NAFF / Least square fit of librations
    if compute_lsfit
        % Compute least square fit of longitudinal libration
        
        num_iter_residual = 5; %10;
        num_freq_trunc    = 40;
        verbose           = true;
        nfreq_per_iter    = num_freq_trunc;

        % Fit to a polynomial of length poly_guess -1
        poly_guess_degree = 2; % 2
        poly_guess = zeros(1,poly_guess_degree+1); % e.g., for degree 2 we need 2+1=3 terms: a0 + a1*t + a2*t^2

        % Least square fit
        % max_iter_lsfit  = 50; %25
        % [AFP_rho_lsfit,    rho_lsfit,    ~, poly_lsfit_rho,    rho_truncated]    = lsfit_libration_recursive(rho_lib,    AFP_peaks_rho,    tspan_new, [], verbose, poly_guess, max_iter_lsfit, num_iter_residual, num_freq_trunc);
        % [AFP_Isigma_lsfit, Isigma_lsfit, ~, poly_lsfit_Isigma, Isigma_truncated] = lsfit_libration_recursive(Isigma_lib, AFP_peaks_Isigma, tspan_new, [], verbose, poly_guess, max_iter_lsfit, num_iter_residual, num_freq_trunc);
        % [AFP_tau_lsfit,    tau_lsfit,    ~, poly_lsfit_tau,    tau_truncated]    = lsfit_libration_recursive(tau_lib,    AFP_peaks_tau,    tspan_new, [], verbose, poly_guess, max_iter_lsfit, num_iter_residual, num_freq_trunc);

        % NAFF fit
        use_hilbert = true;
        [AFP_rho_lsfit,    rho_lsfit,    ~, poly_lsfit_rho,    rho_truncated]    = naff_libration_recursive(rho_lib,    [],    tspan_new, [], verbose, poly_guess, [], num_iter_residual, num_freq_trunc, nfreq_per_iter, use_hilbert);
        [AFP_Isigma_lsfit, Isigma_lsfit, ~, poly_lsfit_Isigma, Isigma_truncated] = naff_libration_recursive(Isigma_lib, [],    tspan_new, [], verbose, poly_guess, [], num_iter_residual, num_freq_trunc, nfreq_per_iter, use_hilbert);
        [AFP_tau_lsfit,    tau_lsfit,    ~, poly_lsfit_tau,    tau_truncated]    = naff_libration_recursive(tau_lib,    [],    tspan_new, [], verbose, poly_guess, [], num_iter_residual, num_freq_trunc, nfreq_per_iter, use_hilbert);


        timespan_tu = tspan_new(end) - tspan_new(1);
        max_period_days = 1.5 * timespan_tu;
        tolerance_pct = 0.1;

        % Print LaTeX table of the amplitudes, frequencies and phases % NB: the fit for θ' could be inserted here, since it is simply θ'=ι+ρ, with ι constant
        table_LaTeX_AFP_lib(AFP_rho_lsfit, AFP_Isigma_lsfit, AFP_tau_lsfit, poly_lsfit_rho, poly_lsfit_Isigma, poly_lsfit_tau, satellite_str, num_freq_trunc, true, tolerance_pct, max_period_days)



        %{
         % Set initial guess for least square fit from FFT peaks
        AFP_guess = AFP_peaks_3;
    
        
        if strcmp(satellite_str,'ganymede')
    
            AFP_add = [5.84e-7 0.279561/24 0;
                9.32e-7 0.019952/24 0;
                7.2e-7  0.0178781/24 0;
                1.05e-5 0.0039288/24 0];
    
            AFP_guess =  [AFP_guess; AFP_add];
        end
        % Fit of \psi
        [AFP_3_lsfit, X_gamma_new_lsfit(:,3), ~, poly_lsfit]  = lsfit_libration_recursive(X_gamma_new(:,3), AFP_guess, tspan_new, [], verbose, poly_guess, max_iter_lsfit, num_iter_residual);
        table_LaTeX_AFP_single(AFP_3_lsfit, poly_lsfit, satellite_str, '$\psi$');
        %}


        % Run this line to save i.c. and frequency fit
        % save_lsfit = false; % if compute_lsfit then saves the new fit
        if save_lsfit
            filename_AFP = sprintf('AFP_%s.mat', satellite_str);
            save(fullfile(filename_AFP),...
                'AFP_rho_lsfit',    'rho_lsfit',    'poly_lsfit_rho',    'rho_truncated', ...
                'AFP_Isigma_lsfit', 'Isigma_lsfit', 'poly_lsfit_Isigma', 'Isigma_truncated', ...
                'AFP_tau_lsfit',    'tau_lsfit',    'poly_lsfit_tau',    'tau_truncated'); %  'AFP_3_lsfit', 'poly_lsfit'
        end
    end

  
  


    %% 2. Generate Plots
    % Polar plot of spin axis and orbit normal precession
    plot_polar_sn_aux(s_new, n_eph, tspan_y_new, ...
        frame, frame_Laplace, i_Laplace, j_Laplace, ...
        sp.style.colors, sp.style.lw_sn, satellite_str, sp.flag.show_legend, ...
        sp.file.snk, sp.dim.wcm_quarter, sp.dim.hcm_quarter_sqr, sp.dim.fontsize, export_flag, sp.flag.auto_zoom_polar);

    % Plot libration angles \rho, \sigma, \tau, i, \epsilon
    plot_libration_angles( ...
        tspan_y_new, epsilon_new, incl_eph_Laplace, ...
        theta_prime, Isigma_lib, tau_lib,...
        theta_prime_bad, Isigma_lib_bad, tau_lib_bad, ...
        AFP_rho, AFP_Isigma, AFP_tau, ...l
        AFP_rho_bad, AFP_Isigma_bad, AFP_tau_bad, ...
        sp.flag.plot_bad, sp.flag.show_legend, sp.file.lib_tile, ...
        amp_unit, tu2s, satellite_str, ...
        sp.style.colors, sp.style.faint_colors, sp.style.lw_main, sp.flag.plot_lib_spectrum, ...
        sp.dim.wcm_half, sp.dim.hcm_half_2, sp.dim.fontsize, export_flag, ...
        sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d);

    % Plot spectrum of the Euler angles
    plot_euler_spectrum(AFP_1, AFP_2, AFP_3, ...
        AFP_1_bad, AFP_2_bad, AFP_3_bad, ...
        amp_unit, day2tu, sp.style.colors, sp.style.faint_colors, sp.style.lw_main, ...
        satellite_str, sp.file.gamma_tile, ...
        sp.dim.wcm_full, sp.dim.hcm_half_1, sp.dim.fontsize, export_flag, ...
        false, false, ...
        sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, ...
        sigma_free_wobble1_d, sigma_free_wobble2_d);

    % Residuals lsfit
    if compute_lsfit
        fig_lib_tile_res = plot_libration_residuals( ...
            tspan_y_new, ...
            rho_lib, rho_lsfit, rho_truncated, ...
            Isigma_lib, Isigma_lsfit, Isigma_truncated, ...
            tau_lib, tau_lsfit, tau_truncated, ...
            dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff, ...
            amp_unit, tu2s, sp.style.colors, sp.style.lw_main, ...
            sp.file.lib_tile, sp.dim.wcm_half, sp.dim.hcm_half_2, sp.dim.fontsize, ...
            sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d);

        fig_lib_tile_fits = plot_libration_fits( ...
            tspan_y_new, ...
            rho_lib, rho_lsfit, rho_truncated, ...
            Isigma_lib, Isigma_lsfit, Isigma_truncated, ...
            tau_lib, tau_lsfit, tau_truncated, ...
            dt, n_freq_fit, do_detrend_log, min_peak_prominence, min_period_diff, ...
            amp_unit, tu2s, sp.style.colors, sp.style.lw_main, ...
            sp.file.lib_tile, sp.dim.wcm_half, sp.dim.hcm_half_2, sp.dim.fontsize, ...
            sigma_free_prec_d, sigma_free_nut_d, sigma_free_lib_d, sigma_free_wobble1_d, sigma_free_wobble2_d);
    end


    %{
    % Plot p_1, p_2
    if plot_p1p2
        fig_p1p2 = figure;
        theta = X_K2B(:,2);
        psi   = X_K2B(:,3);
        p_B(:,1) = sin(theta) .* sin(psi);
        p_B(:,2) = sin(theta) .* cos(psi);
        %p_B(:,3) = cos(theta);
        plot_polar_p1p2_aux(p_B, sp.style.colors, lw_thin, satellite_str)
        export_AA_figure(fig_p1p2, sp.file.p1p2, sp.dim.wcm_quarter, sp.dim.hcm_quarter_sqr, sp.dim.fontsize, export_flag);
    end
    %}


    %% END MAIN LOOP
end