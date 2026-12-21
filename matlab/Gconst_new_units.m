function G_new = Gconst_new_units(massScale, distanceScale, timeScale)
    % This function calculates the value of the gravitational constant G
    % in a unit system defined by the user's scaling factors for mass,
    % distance, and time relative to their SI units.
    %
    % Args:
    %   massScale: Scaling factor for mass relative to kg
    %   distanceScale: Scaling factor for distance relative to meters
    %   timeScale: Scaling factor for time relative to seconds
    %
    % Returns:
    %   G_new: The gravitational constant in the new unit system

    % If only one input is given return values in SI
    if nargin == 0
        massScale = 1;
        distanceScale = 1;
        timeScale = 1;
    end

    % Define the gravitational constant in SI units (m^3 kg^-1 s^-2)
    G_SI = 6.67430e-11; % Update this value if necessary, apparently the result is independent of this setting since masses are computed from GM value

    % Compute the gravitational constant in the new unit system
    G_new = G_SI * distanceScale^(-3) * massScale * timeScale^2;

    % Display the result
    %fprintf('The gravitational constant in the new unit system is: %g (distance unit)^3 (unitMass)^-1 (unitTime)^-2\n', G_new);
end



