function state = body_state_ephemeris(tt, Sat, frame_I, observer, time_unit, dist_unit)
% body_state_ephemeris: Uses the Satellite object to determine frames
%
% tt        : time vector
% Sat       : Satellite object (e.g., Sat = Satellite.create('io'))
% frame_I   : Inertial frame string (e.g., 'J2000')

abcorr = 'NONE';
state = zeros(12, length(tt));

% Unit conversion logic (matching your original)
spice_dist_unit = dist_unit / 1e3; % SPICE uses km
vel_unit = spice_dist_unit / time_unit;

% Extract identifying info from the Class Object
target    = Sat.Name;
frame_BF  = Sat.BodyFrameDTM;
% observer  = Sat.Observer;
% frameI    = Sat.frameI;

for j = 1:length(tt)
    et = tt(j) * time_unit; % convert time to seconds
    dtet = 60;              % seconds

    % Look-up the state for the defined parameters
    starg = mice_spkezr(target, et, frame_I, abcorr, observer);
    r0 = starg.state(1:3) / spice_dist_unit;
    v0 = starg.state(4:6) / vel_unit;

    % Compute the rotation matrix using the object's body-fixed frame
    rotate_I2B      = cspice_pxform(frame_I, frame_BF, et);
    rotate_I2B_min  = cspice_pxform(frame_I, frame_BF, et - dtet);
    rotate_I2B_plus = cspice_pxform(frame_I, frame_BF, et + dtet);

    % Convert rotation matrix to Euler angles
    [psi, theta, phi] = cspice_m2eul(rotate_I2B, 3, 1, 3);
    [psi_plus, theta_plus, phi_plus] = cspice_m2eul(rotate_I2B_plus, 3, 1, 3);
    [psi_min, theta_min, phi_min]    = cspice_m2eul(rotate_I2B_min, 3, 1, 3);

    euler0    = wrapTo2Pi([phi, theta, psi]');
    euler_min = [phi_min, theta_min, psi_min]';
    euler_plus = [phi_plus, theta_plus, psi_plus]';

    % Approximate derivative (rad/unit_time)
    delta_euler = wrapToPi(euler_plus - euler_min);
    
    deuler0 = delta_euler / (2 * dtet);
    
    % Convert from rad/sec to rad/time_unit
    deuler0 = deuler0 * time_unit;

    state(:,j) = [euler0; deuler0; r0; v0;];
end
end