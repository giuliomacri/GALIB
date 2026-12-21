function euler = rotm2euler(R)
%ROTM2EULER Extracts 3-1-3 Euler angles (phi, theta, psi) from a rotation matrix R
%   Assumes r_b = R * r_i (R maps inertial to body frame)
%   Returns euler = [phi; theta; psi] in radians
%   where phi = precession, psi = spin, i.e., R = R_psi * R_theta * R_phi

    % Check input
    if size(R,1) ~= 3 || size(R,2) ~= 3
        error('Input must be a 3x3 matrix');
    end

    % Ensure R is a proper rotation matrix
    if abs(det(R) - 1) > 1e-10 || norm(R'*R - eye(3)) > 1e-10
        error('Input must be a proper rotation matrix (orthonormal and det=1)');
    end

    % Compute theta from R(3,3)
    theta = acos(R(3,3));  % theta ∈ [0, pi]

    % Check for gimbal lock (sin(theta) ~ 0)
    if abs(sin(theta)) < 1e-10
        % Gimbal lock case: theta ~ 0 or pi
        warning('Gimbal lock detected: theta ~ 0 or pi');
        phi_plus_psi = atan2(R(1,2), R(1,1));
        phi = phi_plus_psi;
        psi = 0;  % arbitrary
    else
        % theta = acos(R(3,3))  % stays the same
        phi = atan2(R(3,1), -R(3,2));   % ← precession
        psi = atan2(R(1,3), R(2,3));    % ← spin
    end

    % Wrap to [-pi, pi]
    phi   = wrapToPi(phi);
    theta = wrapToPi(theta);
    psi   = wrapToPi(psi);

    % Return as column vector
    euler = [phi; theta; psi];
end