%% Output in SI units
function [body_mass, body_radii] = constants_ephemeris(body_str, mass_unit, dist_unit)

if nargin == 1
    mass_unit = 1;
    dist_unit = 1;
end

% Check if the string contains numbers and is larger that 20milion
% indicating it is an asteroid and needs to be converted to the other convention
% with 2milion + asteroid code (spice is a mess)
containsNumbers = ~isempty(regexp(body_str, '\d', 'once'));

if containsNumbers == 1 && str2double(body_str) >= 20e6
    body_code = str2double(body_str) - 20e6 + 2e6;
else
% Get the NAIF ID codes of the Earth and the Moon and Planet barycenters
body_code = cspice_bodn2c(body_str);
end

% Retrieve the values of the constants for the Earth
body_gm = cspice_bodvcd(body_code, 'GM', 1);


if body_code >= 10 
    body_radii = cspice_bodvcd(body_code, 'RADII', 3);
elseif body_code < 10
    temp_code = 100*body_code + 99;
    body_radii = cspice_bodvcd(temp_code, 'RADII', 3);
    % read this for more info on the body codes:
    % https://naif.jpl.nasa.gov/pub/naif/SIRTF/percy/aboutbds.htm
else
     warning('unknown body')
     body_radii = 1e3;
end


% Convert the units of the constants from km^3/s^2 to m^3/s^2 and from km to m
body_gm = body_gm * 1e9;
body_radii_SI = body_radii(1) * 1e3; %its a 3x1 vector!

% Compute the mass of the Earth and the Moon from the gravitational parameter
%G_SI = 6.67430e-11; % Universal gravitational constant in m^3/kg/s^2
G_SI = Gconst_new_units(1,1,1); 
body_mass_SI = body_gm / G_SI;

% Convert to given units (SI by default)
body_mass = body_mass_SI /mass_unit;
body_radii = body_radii_SI /dist_unit;