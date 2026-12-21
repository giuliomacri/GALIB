function [frame_Laplace, ...
    R_I2K, R_K2I, ...
    i_Laplace, j_Laplace, k_Laplace]...
    = build_laplace_frame( ...
    satellite_str, ...
    tspan_new, ...
    Sat, ...
    frame_I, observer, ...
    time_unit, dist_unit, ...
    ecliptic_equator, ...
    generate_Laplace_frame)

% Laplace frame relative to the ICRF

frame_Laplace     = sprintf('%s_LP', upper(satellite_str));
tf_filename       = sprintf('%s.tf', frame_Laplace);
body_id           = cspice_bodn2c(satellite_str);


x_unit_vec = [1; 0; 0];
% y_unit_vec = [0; 1; 0];
z_unit_vec = [0; 0; 1];

if generate_Laplace_frame || ~isfile(tf_filename)

    n_eph    = zeros(length(tspan_new), 3);
    pole_eph = zeros(length(tspan_new), 3);

    for j = 1:length(tspan_new)

        ti = tspan_new(j);

        state_ti = body_state_ephemeris( ...
            ti, Sat, frame_I, observer, time_unit, dist_unit);

        r_ti = state_ti(7:9,:);
        v_ti = state_ti(10:12,:);

        % Orbit normal
        h_ti = cross(r_ti, v_ti);
        n_ti = h_ti / norm(h_ti);
        n_eph(j,:) = n_ti;

        % Jupiter pole in inertial frame
        R_J2I = cspice_pxform(ecliptic_equator, frame_I, ti);
        pole_vector_J = R_J2I * z_unit_vec;
        pole_eph(j,:) = pole_vector_J.';
    end

    % Mean pole direction
    mean_pole = mean(pole_eph, 1);
    mean_pole = mean_pole / norm(mean_pole);

    % Laplace plane normal
    n_mean     = mean(n_eph, 1);
    n_centered = n_eph - n_mean;

    C = (n_centered.') * n_centered / size(n_eph, 1);
    [Vec, Val] = eig(C);

    [~, idx_min] = min(diag(Val));
    k_Laplace = Vec(:, idx_min);
    k_Laplace = k_Laplace / norm(k_Laplace);

    if dot(k_Laplace, n_mean) < 0
        k_Laplace = -k_Laplace;
    end

    % Diagnostics
    fprintf('  > Mean Ecliptic/Planet equator pole vector: [%.6f, %.6f, %.6f]\n', mean_pole);
    fprintf('  > Laplace pole (p) reference vector: [%.6f, %.6f, %.6f]\n', k_Laplace);
    fprintf('  > Angle between them (degrees): %.6f°\n', acosd(dot(mean_pole, k_Laplace)));

    %{
    % Build Laplace frame axes
    if abs(dot(x_unit_vec, k_Laplace)) > 0.99
        x_unit_vec = [0; 1; 0];
    end

    i_Laplace = x_unit_vec - dot(x_unit_vec, k_Laplace) * k_Laplace;
    i_Laplace = i_Laplace / norm(i_Laplace);

    j_Laplace = cross(k_Laplace, i_Laplace);
    %}

    % Build Laplace frame axes: e1 = ascending node of the Laplace plane
    % on the ICRF equator (RA = alpha_p + 90 deg), IAU-style convention
    if norm(k_Laplace(1:2)) < 1e-12
        error('Laplace pole parallel to ICRF z-axis: node convention undefined.')
    end
    alpha_p   = atan2(k_Laplace(2), k_Laplace(1));   % pole right ascension [rad]
    i_Laplace = [-sin(alpha_p); cos(alpha_p); 0];    % node direction (unit by construction)
    j_Laplace = cross(k_Laplace, i_Laplace);


    % Rot. mat.
    R_K2I = [i_Laplace(:), j_Laplace(:), k_Laplace(:)];

    if abs(det(R_K2I) - 1) > 1e-8
        error('R_K2I is an improper rotation')
    end

    R_I2K = R_K2I.';

    % Write and load FK
    laplace_frame_tk(R_I2K, frame_Laplace, body_id, tf_filename)

else
    % Load existing frame
    cspice_furnsh(tf_filename)

    R_I2K = cspice_pxform('J2000', frame_Laplace, 0);
    R_K2I = R_I2K.';

    i_Laplace = R_K2I(:,1);
    j_Laplace = R_K2I(:,2);
    k_Laplace = R_K2I(:,3);
end


%% --- LaTeX output for paper Tables B.2 (alpha_p, delta_p) and B.3 (R^P_I) ---
p_L     = k_Laplace(:);
alpha_p = mod(atan2(p_L(2), p_L(1)), 2*pi);
delta_p = asin(p_L(3));
R_P_I   = R_K2I;                                  % columns = P basis in ICRF

assert(norm(R_P_I*R_P_I' - eye(3)) < 1e-10, 'R^P_I not orthonormal');
assert(abs(det(R_P_I) - 1)         < 1e-10, 'det(R^P_I) ~= +1');
assert(abs(R_P_I(3,1))             < 1e-10, 'node convention violated: R(3,1) ~= 0 (stale .tf kernel?)');

fprintf('\n%%%% --- Table B.2 row (%s) ---\n', satellite_str);
fprintf('\t%-8s & $%.4f$ & $%.4f$ \\\\\n', satellite_str, rad2deg(alpha_p), rad2deg(delta_p));
fprintf('%%%% --- Table B.3 block (%s) ---\n', satellite_str);
fprintf('\t         & $% .6f$ & $% .6f$ & $% .6f$ \\\\\n', R_P_I(1,1), R_P_I(1,2), R_P_I(1,3));
fprintf('\t%-8s & $% .6f$ & $% .6f$ & $% .6f$ \\\\\n', satellite_str, R_P_I(2,1), R_P_I(2,2), R_P_I(2,3));
fprintf('\t         & $% .6f$ & $% .6f$ & $% .6f$ \\\\\n', R_P_I(3,1), R_P_I(3,2), R_P_I(3,3));
fprintf('\t\\hline\n');


% Final report
fprintf('  > Laplace pole of %s in the ICRF (J2000), p_I = [%.6f, %.6f, %.6f]\n', ...
    upper(satellite_str), k_Laplace);



end



% Auxiliary function
function laplace_frame_tk(R, frame_name, body_id, tf_filename)
%
% USAGE: cspice_pxform('J2000', frame_name, et);
%

% Open file
fid = fopen(tf_filename,'w');
if fid == -1
    error('Cannot open file %s for writing.', tf_filename);
end

large_int = 1000000;

frame_id = large_int + body_id;

% Write header
fprintf(fid, 'KPL/FK\n\n');
fprintf(fid, '\\begintext\n');
fprintf(fid, 'Frame definition for satellite Laplace Plane\n');
fprintf(fid, 'Generated on %s\n\n', datetime("now"));
fprintf(fid, '\\begindata\n\n');

% Frame definition
fprintf(fid, 'FRAME_%s         = %d\n',              frame_name, frame_id);
fprintf(fid, 'FRAME_%d_NAME        = ''%s''\n',      frame_id, frame_name);
fprintf(fid, 'FRAME_%d_CLASS       = 4\n',           frame_id);
fprintf(fid, 'FRAME_%d_CLASS_ID    = %d\n',          frame_id, frame_id);
fprintf(fid, 'FRAME_%d_CENTER      = %d\n',          frame_id, body_id);
fprintf(fid, 'FRAME_%d_RELATIVE    = ''J2000''\n\n', frame_id);

% TKFRAME definition
fprintf(fid, 'TKFRAME_%s_SPEC     = ''MATRIX''\n',          frame_name);
fprintf(fid, 'TKFRAME_%s_RELATIVE = ''J2000''\n',           frame_name);
fprintf(fid, 'TKFRAME_%s_MATRIX   = ( %.16f %.16f %.16f\n', frame_name, R(1,:));
fprintf(fid, '                                 %.16f %.16f %.16f\n',    R(2,:));
fprintf(fid, '                                 %.16f %.16f %.16f )\n',  R(3,:));

fprintf(fid, '\n\\begintext\n');
fclose(fid);

fprintf('TK frame written to %s\n', tf_filename);


% Load the kernel and verify
cspice_furnsh(tf_filename);

end

