function XX_K2B = euler_I2B_to_K2B(XX_I2B, R_K2I)


% Check if 1 column → convert to 1 row
scalar_input = false;
if length(XX_I2B(:,1)) == 6 && isscalar(XX_I2B(1,:))
    XX_I2B = XX_I2B(:)'; % force to row
    scalar_input = true;
end


% Initialize output — same size as input
XX_K2B = XX_I2B;

N = size(XX_I2B, 1); % number of states

for i = 1:N
    % Extract angles and angular velocity for current state
    angles_i = XX_I2B(i,1:3)';
    dangles_i = XX_I2B(i,4:6)';
    omega_i = euler2omega(angles_i, dangles_i);

    % Rotation from Inertial to Body
    R_I2B = euler2rotation(angles_i, 'I2B');

    % Rotation from Laplace frame to Body
    R_K2B = R_I2B * R_K2I;

    % Extract new Euler angles in Laplace frame
    % [psi_new, theta_new, phi_new] = cspice_m2eul(R_K2B, 3, 1, 3);
    % angles_new = [phi_new; theta_new; psi_new];

    angles_new = rotm2euler(R_K2B);

    % Compute new Euler angle rates
    rates_new = euler_rate(angles_new, omega_i);

    % Store in output
    XX_K2B(i,1:3) = angles_new';
    XX_K2B(i,4:6) = rates_new';
end

% Make the angles continuous
XX_K2B(:,1) = unwrap(XX_K2B(:,1));
XX_K2B(:,2) = unwrap(XX_K2B(:,2));
XX_K2B(:,3) = unwrap(XX_K2B(:,3));

    
if scalar_input
    XX_K2B = XX_K2B(:);

end
end