function cfg = paper_config()
% PAPER_CONFIG Run configuration of Macri & Casotto (2026), A&A
%
% Rigid triaxial satellites, differential correction of the initial
% conditions on the six state variables, and NAFF fit of the libration
% parameters (Tables D.1-D.4). Edit the values below to change the run.

cfg = struct();

% Satellites to process: any of 'io', 'europa', 'ganymede', 'callisto'
cfg.satellite_list = {'io', 'europa', 'ganymede', 'callisto'};

% Time settings of the differential correction
cfg.t0_sec     = 0;      % initial time, seconds from J2000.0 (TDB)
cfg.dt_sec     = 3600;   % step size (s)
cfg.n_years_fw = 5;      % forward span of the DC arc (years)
cfg.n_years_bw = 0;      % backward span of the DC arc (years, <= 0)
cfg.max_iter   = 5;      % maximum number of DC iterations

% Estimated variables: the initial state (Euler angles and their rates)
cfg.all_var_names = string({'phi', 'theta', 'psi', 'dphi', 'dtheta', 'dpsi', ...
    'I11', 'I22', 'I33', 'I12', 'I13', 'I23', 'k_damping', 'h2'});
cfg.all_var_labels = {'$\varphi_{0}$','$\theta_{0}$','$\psi_{0}$', ...
                  '$\dot{\varphi}_{0}$','$\dot{\theta}_{0}$','$\dot{\psi}_{0}$', ...
                  '$I_{11}$','$I_{22}$','$I_{33}$','$I_{12}$','$I_{13}$','$I_{23}$', ...
                  '$k_{\mathrm{o}$', '$h_2$'};
cfg.vars_to_correct = cfg.all_var_names(1:6);
cfg.param_mode      = 1;

% Rigid body, synthetic observations from the integrated state
cfg.laser_obs        = false;
cfg.fit_to_ephemeris = false;
cfg.has_ocean        = false;

% Final integration over the full ephemeris span (1600-2200)
cfg.new_integration = true;

% Output and analysis flags
cfg.export_flag            = true;   % export the figures to images/
cfg.save_integration       = false;
cfg.generate_Laplace_frame = false;  % true: rebuild <SAT>_LP.tf from the ephemerides
cfg.integrate_in_ICRF      = true;
cfg.compute_lsfit          = true;   % NAFF fit of rho, iota*sigma, tau (Tables D.1-D.4)
cfg.save_lsfit             = false;

fprintf('\n================ CONFIGURATION SUMMARY ================\n');
fprintf('  Satellites selected:  %s\n', strjoin(cfg.satellite_list, ', '));
fprintf('  Variables to correct: %s\n', strjoin(cfg.vars_to_correct, ', '));
fprintf('  DC arc:               %g yr from t0 = %g s, dt = %g s, %d iterations max\n', ...
    cfg.n_years_fw, cfg.t0_sec, cfg.dt_sec, cfg.max_iter);
fprintf('=======================================================\n\n');
end
