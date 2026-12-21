function static_potential_model = plot_tidal_potential_map(time, satellite_str, planet_str, sun_str, ...
    euler, R_satellite, M_satellite, M_planet, M_sun, h_2, ...
    frame_fixed, frame_inertial, ...
    mass_unit, dist_unit, time_unit, export_flag)
%PLOT_TIDAL_POTENTIAL_MAP
% Computes and plots degree-2 tidal potential maps (Planet + Sun).
%
% Features:
%   - Instantaneous total tidal potential map (last epoch)
%   - Maximum total tidal potential at each location over a time span
%   - Diagnostics comparing Planet vs. Sun impact
%
% INPUT:
%   time            Scalar or vector of times in system units
%   satellite_str   Target body (e.g. 'ganymede')
%   planet_str      Perturbing body 1 (e.g. 'jupiter')
%   sun_str         Perturbing body 2 (e.g. 'sun')
%   R_satellite     Satellite radius (system units)
%   M_satellite     Satellite mass (system units) <--- ADDED for g calculation
%   M_planet        Planet mass (system units)
%   M_sun           Sun mass (system units)
%   h_2             Love number
%   frame_fixed     Body-fixed frame (e.g. 'IAU_GANYMEDE')
%   frame_inertial  Inertial frame (e.g. 'J2000')
%   mass_unit       Mass unit (kg)
%   dist_unit       Distance unit (m)
%   time_unit       Time unit (s)
%   export_flag     true/false
%   euler           (Optional) 3xN euler angles if not using SPICE for rotation
%
% OUTPUT;
%   U_static_fun    Gridded interpolant function (lat, lon) of the static potential in custom units
% -------------------------------------------------------------------------
% Images path
% -------------------------------------------------------------------------
images_subfolder = 'images/';

% -------------------------------------------------------------------------
% Constants and units
% -------------------------------------------------------------------------
Gconst = Gconst_new_units(mass_unit, dist_unit, time_unit);
GM_planet = Gconst * M_planet;
GM_sun    = Gconst * M_sun;

km2du = 1e3 / dist_unit;
potential2SI = (dist_unit / time_unit)^2;

% Ensure column vector time
time = time(:);
et_vec = time * time_unit; % seconds

% -------------------------------------------------------------------------
% OPTIMIZATION: Simple Downsampling
% -------------------------------------------------------------------------
MIN_DT = 600; % seconds (e.g., 10 mins)

if numel(et_vec) > 1
    % 1. Calculate how many steps to jump (stride)
    total_time = et_vec(end) - et_vec(1);
    avg_dt     = total_time / (numel(et_vec) - 1);
    stride     = max(1, ceil(MIN_DT / avg_dt));
    
    % 2. Generate indices: 1, 1+stride, ..., and FORCE the last index
    idx = unique([1 : stride : numel(et_vec), numel(et_vec)]);
    
    % 3. Apply to data
    et_vec = et_vec(idx);
    if nargin > 15 % Check against new number of arguments
        euler = euler(:, idx);
    end
end
Nt = numel(et_vec);

% -------------------------------------------------------------------------
% Surface grid (Flexible Resolution)
% -------------------------------------------------------------------------
grid_res_deg = 0.5; 
lat_vec_deg = -90 : grid_res_deg : 90;
lon_vec_deg = 0 : grid_res_deg : 360;

lat_vec_rad = deg2rad(lat_vec_deg);
lon_vec_rad = deg2rad(lon_vec_deg);

[lon_deg, lat_deg] = meshgrid(lon_vec_deg, lat_vec_deg);

lat_rad = deg2rad(lat_deg);
lon_rad = deg2rad(lon_deg);

x_surf = cos(lat_rad) .* cos(lon_rad);
y_surf = cos(lat_rad) .* sin(lon_rad);
z_surf = sin(lat_rad);

fprintf('  > Plotting tidal potential map... \n')
fprintf('  > Grid resolution: %.2f deg/point (%d x %d points)\n', ...
    grid_res_deg, size(lon_deg,1), size(lon_deg,2));
fprintf('  > Downsampled to %d steps \n', numel(et_vec));

% Allocate maps
U_map_max = -inf(size(lat_deg));
U_map_min =  inf(size(lat_deg));
U_map_sum =  zeros(size(lat_deg));

% Track max magnitude for diagnostics (using SI units)
max_U_planet_SI = 0;
max_U_sun_SI    = 0;

% -------------------------------------------------------------------------
% Time loop
% -------------------------------------------------------------------------
for k = 1:Nt
    et = et_vec(k);

    % --- 1. Orientation (Inertial to Body-Fixed) ---
    try
        if nargin <= 15
            R_I2B = cspice_pxform(frame_inertial, frame_fixed, et);
        else
            R_I2B = euler2rotation(euler(:,k),'I2B');
        end
    catch
        warning('Rotation matrix failure at time index %d', k);
        continue
    end

    % --- 2. Planet Contribution ---
    try
        st_p = cspice_spkezr(planet_str, et, frame_inertial, 'NONE', satellite_str);
        r_planet_I_km = st_p(1:3);
        r_planet_B = (R_I2B * r_planet_I_km) * km2du;
        d_p = norm(r_planet_B);
        u_p = r_planet_B / d_p;

        cos_beta_p = x_surf * u_p(1) + y_surf * u_p(2) + z_surf * u_p(3);
        
        % Degree-2 tidal potential (Planet)
        coeff_p = (GM_planet / (2*d_p^3)) * R_satellite^2;
        U_planet = coeff_p * (3*cos_beta_p.^2 - 1);
        
        % Track max planet potential
        max_U_planet_SI = max(max_U_planet_SI, max(abs(U_planet(:))) * potential2SI);
    catch
        U_planet = zeros(size(lat_deg));
    end

    % --- 3. Sun Contribution ---
    try
        st_s = cspice_spkezr(sun_str, et, frame_inertial, 'NONE', satellite_str);
        r_sun_I_km = st_s(1:3);
        r_sun_B = (R_I2B * r_sun_I_km) * km2du;
        d_s = norm(r_sun_B);
        u_s = r_sun_B / d_s;

        cos_beta_s = x_surf * u_s(1) + y_surf * u_s(2) + z_surf * u_s(3);

        % Degree-2 tidal potential (Sun)
        coeff_s = (GM_sun / (2*d_s^3)) * R_satellite^2;
        U_sun = coeff_s * (3*cos_beta_s.^2 - 1);
        
        % Track max sun potential
        max_U_sun_SI = max(max_U_sun_SI, max(abs(U_sun(:))) * potential2SI);
    catch
        U_sun = zeros(size(lat_deg));
    end

    % --- 4. Total Potential ---
    U_map = U_planet + U_sun;

    % Convert to SI for storage/stats
    U_map_SI = U_map * potential2SI;


    U_map_max = max(U_map_max, U_map_SI);
    U_map_min = min(U_map_min, U_map_SI);
    U_map_sum = U_map_sum + U_map_SI;
end

U_map_range = U_map_max - U_map_min;

% -------------------------------------------------------------------------
% Compute Static Potential & Interpolant
% -------------------------------------------------------------------------
U_static_grid_SI = U_map_sum / Nt; % SI units

% Convert to custom units
U_static_grid = U_static_grid_SI / potential2SI;

% gradient(F, h) computes partial derivatives. 
% Since U_static_grid corresponds to meshgrid(lon, lat), the columns are Lon, rows are Lat.
% output [Gx, Gy] -> [d/dLon, d/dLat]
% Calcola il gradiente grezzo (Delta Potenziale per "passo griglia")
[GradLonMap, GradLatMap] = gradient(U_static_grid);

% Calcola quanto è grande un passo in RADIANTI
% Se la griglia è di 1 grado, dLat_step_rad è circa 0.0174
dLat_step_rad = deg2rad(grid_res_deg); 
dLon_step_rad = deg2rad(grid_res_deg);

% Conversione (Dividi per il passo in radianti)
dU_dlat_grid = GradLatMap / dLat_step_rad;
dU_dlon_grid = GradLonMap / dLon_step_rad;

% Create griddedInterpolant objects
% Inputs must be {rows_coord, cols_coord} i.e. {latitude, longitude}
U_static_Interp = griddedInterpolant({lat_vec_rad, lon_vec_rad}, U_static_grid, 'linear', 'none');
dU_static_dlat_Interp   = griddedInterpolant({lat_vec_rad, lon_vec_rad}, dU_dlat_grid,  'linear', 'none');
dU_static_dlon_Interp   = griddedInterpolant({lat_vec_rad, lon_vec_rad}, dU_dlon_grid,  'linear', 'none');

% Generate object to store the functions
static_potential_model = struct();

% Create SMART Wrappers (Handle periodicity and limits)
% Wrappa la Longitudine [0, 2pi]
% Blocca la Latitudine [-pi/2, pi/2] per evitare NaN ai poli
static_potential_model.U_static_fun         = @(lat, lon) U_static_Interp( max(-pi/2, min(pi/2, lat)), mod(lon, 2*pi) );
static_potential_model.dU_static_dlat_fun   = @(lat, lon) dU_static_dlat_Interp(   max(-pi/2, min(pi/2, lat)), mod(lon, 2*pi) );
static_potential_model.dU_static_dlon_fun   = @(lat, lon) dU_static_dlon_Interp(   max(-pi/2, min(pi/2, lat)), mod(lon, 2*pi) );

fprintf('  > Static potential and derivatives computed.\n');
fprintf('  > Interpolants U_static(lat_rad, lon_rad) and derivatives created.\n');

% -------------------------------------------------------------------------
% Plot 1: Static Tidal Potential (Time Averaged)
% -------------------------------------------------------------------------
filename_static = fullfile(images_subfolder, ...
    sprintf('%s_tidal_potential_static', satellite_str));

plot_map(lon_deg, lat_deg, U_static_grid_SI, ...
    sprintf('Static part (time-averaged) of the tidal potential on %s', satellite_str), ...
    filename_static, export_flag);

% -------------------------------------------------------------------------
% Plot: maximum over time
% -------------------------------------------------------------------------
filename_range = fullfile(images_subfolder, ...
    sprintf('%s_tidal_potential_range', satellite_str));

% BUG FIX: Passing M_satellite instead of M_planet
plot_map_range(lon_deg, lat_deg, U_map_range, ...
    sprintf('Range of the tidal potential on %s', satellite_str), ...
    filename_range, ...
    R_satellite, M_satellite, h_2, ...
    mass_unit, dist_unit, time_unit, ...
    export_flag);

% -------------------------------------------------------------------------
% Diagnostics
% -------------------------------------------------------------------------
fprintf('\n======================================\n');
fprintf('     TIDAL POTENTIAL DIAGNOSTICS      \n');
fprintf('======================================\n');
fprintf('Main Perturber (%s) Max Potential: %.4e m^2/s^2\n', planet_str, max_U_planet_SI);
fprintf('Second Body    (%s) Max Potential: %.4e m^2/s^2\n', sun_str,    max_U_sun_SI);
if max_U_planet_SI > 0
    ratio = (max_U_sun_SI / max_U_planet_SI) * 100;
    fprintf('Tidal potential ratio U(%s)/U(%s):  %.4f %%\n', sun_str, planet_str, ratio);
end
fprintf('======================================\n\n');

end

function plot_map(LON, LAT, V, title_str, filename, export_flag)

fig = figure('Name', title_str);
contourf(LON, LAT, V, 20, 'LineColor', 'none');

xlabel('Longitude $\lambda$', 'Interpreter', 'latex');
ylabel('Latitude $\phi$', 'Interpreter', 'latex');
% title(title_str, 'Interpreter', 'latex');

axis equal
xlim([0 360]);
ylim([-90 90]);
set(gca, ...
    'XTick', 0:60:360, ...
    'YTick', -90:30:90, ...
    'FontSize', 12, ...
    'TickLabelInterpreter', 'latex');
lbl = @(v) arrayfun(@(x) sprintf('$%d^\\circ$', x), v, 'UniformOutput', false);
set(gca, 'XTickLabel', lbl(0:60:360), 'YTickLabel', lbl(-90:30:90));   % degree symbols on the ticks

grid on
box on

colormap(parula);
cbar = colorbar;
cbar.Label.Interpreter = 'latex';
cbar.Label.String = 'Tidal potential $\mathcal{U}_2$ ($\mathrm{m}^2\,\mathrm{s}^{-2}$)';
cbar.Ruler.TickLabelRotation = 90;

% Export
AR = 16/10;
wcm = 18;
hcm = wcm / AR;
fontsize = 12;

export_AA_figure(fig, filename, ...
    wcm, hcm, fontsize, export_flag);
end


function plot_map_range(LON, LAT, dV, title_str, filename, ...
    R_satellite, M_satellite, h_2, ...
    mass_unit, dist_unit, time_unit, export_flag)

% Constants
Gconst = Gconst_new_units(mass_unit, dist_unit, time_unit);

% BUG FIX VERIFICATION: M_satellite should be the mass of the satellite
GM_sat  = Gconst * M_satellite; 

% Surface gravity (needed to compute displacement dr)
g = GM_sat / R_satellite^2;   % system units
g_SI = g * dist_unit / time_unit^2;

fprintf('  > Surface gravity g = %.3f m/s^2\n', g_SI);

fig = figure('Name', title_str);
contourf(LON, LAT, dV, 20, 'LineColor','none');

xlabel('Longitude $\lambda$', 'Interpreter','latex');
ylabel('Latitude $\phi$', 'Interpreter','latex');

axis equal
xlim([0 360]);
ylim([-90 90]);

set(gca, ...
    'XTick', 0:60:360, ...
    'YTick', -90:30:90, ...
    'FontSize', 12, ...
    'TickLabelInterpreter','latex');
lbl = @(v) arrayfun(@(x) sprintf('$%d^\\circ$', x), v, 'UniformOutput', false);
set(gca, 'XTickLabel', lbl(0:60:360), 'YTickLabel', lbl(-90:30:90));   % degree symbols on the ticks

grid on
box on
colormap(parula);

% --- Primary colorbar: potential ---
cbar = colorbar;
cbar.Label.Interpreter = 'latex';
cbar.Label.String = ...
    'Tidal potential range $\Delta \mathcal{U}_2$ ($\mathrm{m}^2\,\mathrm{s}^{-2}$)';
cbar.Ruler.TickLabelRotation = 90;

% Export
AR = 16/10;
wcm = 18;
hcm = wcm / AR;
fontsize = 12;

export_AA_figure(fig, filename, ...
    wcm, hcm, fontsize, export_flag);
end