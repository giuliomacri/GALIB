function omega_B = euler2omega(euler, deuler)
% Converts the 3-1-3 Euler angles (phi, theta, psi) and their derivatives
% into angular velocity in the body frame.
%
% Input options:
%  - euler, deuler: Each is 3x1 or 1x3 vector
%  - XX: a single 6x1, 1x6, or Nx6 matrix with [phi, theta, psi, dphi, dtheta, dpsi]
%
% Output:
%  - omega_B: Angular velocity in body frame (3x1 or Nx3 if batch input)

    if nargin == 1
        XX = euler;  % `euler` actually holds all 6 components

        % Handle vector input (6x1 or 1x6)
        if isvector(XX) && numel(XX) == 6
            if size(XX, 1) == 6
                euler  = XX(1:3);
                deuler = XX(4:6);
            else
                euler  = XX(1:3).';
                deuler = XX(4:6).';
            end

        % Handle matrix input (Nx6 or 6xN)
        elseif size(XX, 2) == 6
            euler  = XX(:, 1:3);
            deuler = XX(:, 4:6);
        elseif size(XX, 1) == 6
            euler  = XX(1:3, :).';
            deuler = XX(4:6, :).';
        else
            error('Invalid XX format: must be [6x1], [1x6], [Nx6], or [6xN]');
        end
    else
        % Two inputs: ensure column vectors
        if isrow(euler),  euler  = euler.'; end
        if isrow(deuler), deuler = deuler.'; end
    end

    % Single vector case → ensure 3x1 output
    if isvector(euler)
        theta = euler(2);
        psi   = euler(3);

        Jinv = [sin(theta)*sin(psi),  cos(psi), 0;
                sin(theta)*cos(psi), -sin(psi), 0;
                cos(theta),          0,         1];

        omega_B = Jinv * deuler;  % result is 3x1

    else
        % Matrix case: each row = one sample
        N = size(euler, 1);
        omega_B = zeros(3, N);  % preallocate 3xN

        for i = 1:N
            theta = euler(i, 2);
            psi   = euler(i, 3);

            Jinv = [sin(theta)*sin(psi),  cos(psi), 0;
                    sin(theta)*cos(psi), -sin(psi), 0;
                    cos(theta),          0,         1];

            omega_B(:, i) = Jinv * deuler(i, :).';  % 3x1 vector
        end
    end
end



%{
% Converts the 3-1-3 Euler angles that define the rotation R such that:
% R =  R(phi, theta, psi) = Rz(psi) * Rx(theta) * Rz(phi)
% r_B = R * r_I, 
% where r_I are the coordinates in the inertial frame, and r_B the 
% coordinates of the same vector in the body frame
% and their derivatives deuler = d/dt(phi, theta, psi)in angular velocities 
% in the body frame omega = omega_B;

function omega_B = euler2omega(euler, deuler)

    % Ensure inputs are column vectors
    if isrow(euler)
        euler = euler.';
    end
    if isrow(deuler)
        deuler = deuler.';
    end

    theta = euler(2);
    psi = euler(3);

    Jinv = [sin(theta)*sin(psi),  cos(psi), 0;
            sin(theta)*cos(psi), -sin(psi), 0;
            cos(theta),          0,         1 ];
    
    omega_B = Jinv * deuler;
end
%}