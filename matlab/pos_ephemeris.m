function xv_body = pos_ephemeris(et, target, i, time_unit, dist_unit, frame, observer)

if nargin < 7
    observer = '0';
end

% Convert from ephemeris (km, s) units to custom units
dist_unit_eph = dist_unit / 1e3; 
vel_unit_eph = dist_unit_eph/time_unit;

abcorr   = 'NONE';

t = et*time_unit;
starg = mice_spkezr(target, t, frame, abcorr, observer);

if i == 1 || i == 2 || i == 3
    xv_body = starg.state(i)/dist_unit_eph; 
elseif i == 4 || i == 5 || i == 6
    xv_body = starg.state(i)/vel_unit_eph;  
end


end


