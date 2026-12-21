function set_custom_yticks_td(varargin)
%SET_CUSTOM_YTICKS Customizes Y-axis ticks and limits based on input vectors
%
%   set_custom_yticks(var1, var2, ..., varN)
%
%   Accepts any number of input vectors, computes global min/max,
%   and adjusts Y-axis ticks and limits accordingly.

% Rotate y-tick labels by 90 degrees
ytickangle(90);
ax = gca;
grid off

% Concatenate all inputs into one array to compute min/max
all_data = [];
for k = 1:nargin
    v = varargin{k};

    all_data = [all_data, v(:)'];  % flatten and append

end

    % Determine min and max of combined data
    min_tick = min(all_data);
    max_tick = max(all_data);
    alim = min_tick;
    blim = max_tick;
    lims = [alim, blim] * 1.02; % 2% margin on axis limits

    coeff = 1.2;
    if     max(abs(max_tick),abs(min_tick)) >= coeff * 1e-2
        dtick = 2e-2; exp = 1e-2;
    elseif max(abs(max_tick),abs(min_tick)) >= coeff * 1e-3
        dtick = 2e-3; exp = 1e-3;
    elseif max(abs(max_tick),abs(min_tick)) >= coeff * 1e-4
        dtick = 6e-4; exp = 1e-4;
    elseif max(abs(max_tick),abs(min_tick)) >= coeff * 1e-5
        dtick = 2e-5; exp = 1e-5;
    elseif max(abs(max_tick),abs(min_tick)) >= coeff * 1e-6
        dtick = 2e-6; exp = 1e-6;
    else
        dtick = 2e-7; exp = 1e-7;
    end
    
    tempmin_tick = round(min_tick / 10^(round(log10(exp))));
    min_tick = tempmin_tick * 10^(round(log10(exp)));
    y_ticks_pos = 0 :  exp : (max_tick + dtick);
    y_ticks_neg = 0 : -exp : (min_tick - dtick);
    y_ticks = unique(sort([y_ticks_neg, y_ticks_pos])); % Merge and sort

    ax.YMinorTick = 'on';
    ax.XMinorTick = 'on';
    ax.YAxis.Exponent = round(log10(exp));
    ax.YAxis.MinorTickValues = y_ticks;

    ylim(lims);


end