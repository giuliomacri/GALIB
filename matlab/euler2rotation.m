function R = euler2rotation(euler, type)

%cf: https://aa.usno.navy.mil/downloads/reports/Archinaletal2011a.pdf

% if type = 'B2I' (default) it returns the rotation matrix from body-fixed to inertial frame
% if type = 'I2B'           it returns the rotation matrix from inertial frame body-fixed 

% 'I2B': r_B = A * r_I, where r_I is wrt the inertial frame where A = R_{I -> B} and r_B is wrt the body axes
% 'B2I': r_I = A^-1 * r_B = A' * r_B


if nargin == 1
    type = 'B2I';
end


phi =   euler(1);
theta = euler(2);
psi =   euler(3);

Dphi = [cos(phi), sin(phi), 0;
    -sin(phi), cos(phi), 0;
    0, 0, 1];

Ctheta = [1, 0, 0;
    0, cos(theta), sin(theta);
    0, -sin(theta), cos(theta)];

Bpsi = [cos(psi), sin(psi), 0;
    -sin(psi), cos(psi), 0;
    0, 0, 1];

A = (Bpsi * Ctheta * Dphi);

if strcmp(type, 'B2I')
    R = A';
elseif strcmp(type, 'I2B')
    R = A;
end


end

