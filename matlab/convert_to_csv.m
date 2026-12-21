%% make_csv.m
% Convert the saved TRIBITES integrations (X_<sat>*.mat) into CSV, keeping the
% original integration time step and full double precision.
% Run in the folder with the .mat files.

sats = {'io','europa','ganymede','callisto'};
tu2s = 3600;                 % time unit = 1 hour
t0   = 0;                    % J2000.0

hdr = 't_sec,phi_rad,theta_rad,psi_rad,phidot_rads,thetadot_rads,psidot_rads\n';
fmt = '%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n';

for i = 1:numel(sats)
    f = dir(sprintf('X_%s*.mat', sats{i}));
    if isempty(f), warning('no .mat for %s', sats{i}); continue; end

    S = load(f(1).name, 'X_new', 'tspan_new');

    t_sec = (S.tspan_new(:) - t0) * tu2s;        % seconds past J2000.0
    M = [t_sec, ...
         S.X_new(:,1), S.X_new(:,2), S.X_new(:,3), ...
         S.X_new(:,4)/tu2s, S.X_new(:,5)/tu2s, S.X_new(:,6)/tu2s].';   % rad/s

    fname = sprintf('%s_euler_icrf.csv', sats{i});
    fid = fopen(fname, 'w');
    fprintf(fid, hdr);
    fprintf(fid, fmt, M);
    fclose(fid);

    fprintf('%s: %d rows\n', sats{i}, size(M,2));
end