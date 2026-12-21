
%% Aux functions
function XX = vartheta_func(t, X0, vartheta_0, vartheta_1, t0)
% XX_VARTETHA_FUNC generates the resonant state vector XX at times t
%
% Inputs:
%   t          - time vector (1×N or N×1)
%   X0_true    - base state vector [x1; x2; x4; x5], total length 5
%   vartheta_0 - initial angle
%   vartheta_1 - angular velocity
%   t0         - reference time (usually tspan(1))
%
% Output:
%   XX         - [6×N] matrix, each column is the state at time t(i)

    t = t(:)';  % ensure row vector
    N = length(t);
    XX = zeros(N,6);

    % Time-varying angle
    vartheta = vartheta_0 + vartheta_1 * (t - t0);

    % Build state vector row by row
    XX(:,1) = X0(1);
    XX(:,2) = X0(2);
    XX(:,3) = vartheta;
    XX(:,4) = X0(4);
    XX(:,5) = X0(5);
    XX(:,6) = vartheta_1;
end