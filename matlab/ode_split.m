function [t_combined, y_combined] = ode_split(odefun, tsetting, y0, options, integrator)
% ODE_SPLIT integrates ODEs forward and backward strictly from an epoch t0.
%
% Input 'tsetting' must be a struct with the following fields:
%
%   MODE A (Custom Observation Times):
%       tsetting.t0    = epoch (initial condition time)
%       tsetting.tspan = array of requested times (e.g., [-100, -10, 0, 10, 20])
%
%   MODE B (Uniform Grid):
%       tsetting.t0 = epoch
%       tsetting.ti = backward end time (must be <= t0)
%       tsetting.tf = forward end time  (must be >= t0)
%       tsetting.dt = time step (positive scalar)

% Start time
fprintf('  > Integration started... \n')
tic1 = tic;

if nargin < 5
    integrator = 'ode89'; % default
end
integrator_fun = str2func(integrator);

%% --- MODE 0: tsetting is not struct, default to standard ode45 behaviour
if ~isstruct(tsetting)
    tspan = tsetting;
    [t_combined, y_combined] = integrator_fun(odefun, tspan, y0, options); 
    return; %error('tsetting must be a struct. See function help for details.');
end



%% --- MODE A: Custom vector of time points ---

if isfield(tsetting, 'tspan')
    t0 = tsetting.t0;
    tspan = tsetting.tspan(:); % Ensure column vector
    
    % Separate requested times into backward and forward (ignoring duplicate t0s)
    tb_req = sort(tspan(tspan < t0), 'descend'); 
    tf_req = sort(tspan(tspan > t0), 'ascend');  
    
    t_combined = [];
    y_combined = [];
    
    % 1. Backward Integration
    if ~isempty(tb_req)
        tspan_b = [t0; tb_req];
        [tbw, ybw] = integrator_fun(odefun, tspan_b, y0, options);
        
        % If requesting specific discrete points, strip MATLAB's internal steps
        if numel(tspan_b) == 2
            tbw = [tbw(1); tbw(end)];
            ybw = [ybw(1,:); ybw(end,:)];
        end
        
        t_combined = flip(tbw);
        y_combined = flip(ybw);
    end
    
    % 2. Forward Integration
    if ~isempty(tf_req)
        tspan_f = [t0; tf_req];
        [tfw, yfw] = integrator_fun(odefun, tspan_f, y0, options);
        
        if numel(tspan_f) == 2
            tfw = [tfw(1); tfw(end)];
            yfw = [yfw(1,:); yfw(end,:)];
        end
        
        if isempty(t_combined)
            t_combined = tfw;
            y_combined = yfw;
        else
            % Stitch together, dropping the duplicate t0
            t_combined = [t_combined; tfw(2:end)];
            y_combined = [y_combined; yfw(2:end,:)];
        end
    end
    
    % Fallback if user only asked for t0
    if isempty(t_combined)
        t_combined = t0;
        y_combined = y0(:)';
    end

%% --- MODE B: Uniform Grid ---
elseif isfield(tsetting, 'ti') && isfield(tsetting, 'tf') && isfield(tsetting, 'dt')
    t0 = tsetting.t0;
    ti = tsetting.ti;
    tf = tsetting.tf;
    dt = tsetting.dt;
    
    t_combined = [];
    y_combined = [];

    % 1. Backward integration
    if ti < t0
        tspan_b = t0 : -dt : ti;
        [tbw, ybw] = integrator_fun(odefun, tspan_b, y0, options);
        
        t_combined = flip(tbw);
        y_combined = flip(ybw);
    elseif ti > t0
        error('For Mode B, tsetting.ti must be <= tsetting.t0');
    end

    % 2. Forward integration
    if tf > t0
        tspan_f = t0 : dt : tf;
        [tfw, yfw] = integrator_fun(odefun, tspan_f, y0, options);
        
        if isempty(t_combined)
            t_combined = tfw;
            y_combined = yfw;
        else
            t_combined = [t_combined; tfw(2:end)];
            y_combined = [y_combined; yfw(2:end,:)];
        end
    elseif tf < t0
         error('For Mode B, tsetting.tf must be >= tsetting.t0');
    end
    
    % Fallback if ti == t0 and tf == t0
    if isempty(t_combined)
        t_combined = t0;
        y_combined = y0(:)';
    end

else
    error('tsetting struct must contain either "tspan" OR ("ti", "tf", "dt").');
end

% Print time elapsed
toc1 = toc(tic1);
fprintf('  > Integration time: %.2f sec \n',toc1)

end


%{
function [t_combined, y_combined] = ode_split(odefun, tsetting, y0, options, integrator)
% ODE_SPLIT integrates ODEs either:
%  (A) using tsetting = custom vector of time points
%  (B) using tsetting = [t0, ti, tf, dt]
%
% BACKWARD COMPATIBLE with all old calls.
%
% Output:
%   t_combined : time vector used by integrator
%   y_combined : solution at those times

% Start time
fprintf('  > Integration started... \n')
tic1 = tic;

if nargin < 5
    integrator = 'ode89'; % default
end
integrator_fun = str2func(integrator);

% --- CASE A: tsetting is a vector of time points ---
if ~isscalar(tsetting) && ((numel(tsetting) == 2) || numel(tsetting) > 4)
    t_combined = tsetting(:);  % ensure column vector
    [t_combined, idx] = sort(t_combined); % must be monotonic

    % Integrate directly at requested times
    [t_sorted, y_sorted] = integrator_fun(odefun, t_combined, y0, options);

    % No need to unsort (sorted = output order)
    t_combined = t_sorted;
    y_combined = y_sorted;

    % Print time elapsed
    toc1 = toc(tic1);
    fprintf('  > Integration time: %.2f sec \n',toc1)
    return;
end

% --- CASE B: tsetting = [t0 ti tf dt] ---
if numel(tsetting) ~= 4
    error('tsetting must be either 4 elements or a vector of times.');
end

% t0 = tsetting.t0;
% ti = tsetting.ti;
% tf = tsetting.tf
% dt = tsetting.dt

t0 = tsetting(1);
ti = tsetting(2);
tf = tsetting(3);
dt = tsetting(4);

t_combined = [];
y_combined = [];

% -------- BACKWARD integration --------
if ti ~= t0
    tspan_b = t0 : -dt : ti;
    [tbw, ybw] = integrator_fun(odefun, tspan_b, y0, options);

    t_combined = flip(tbw);
    y_combined = flip(ybw);
end

% -------- FORWARD integration --------
if tf ~= t0
    tspan_f = t0 : dt : tf;
    [tfw, yfw] = integrator_fun(odefun, tspan_f, y0, options);

    if isempty(t_combined)
        t_combined = tfw;
        y_combined = yfw;
    else
        t_combined = [t_combined; tfw(2:end)];
        y_combined = [y_combined; yfw(2:end,:)];
    end
end

% Print time elapsed
toc1 = toc(tic1);
fprintf('  > Integration time: %.2f sec \n',toc1)


end


%}