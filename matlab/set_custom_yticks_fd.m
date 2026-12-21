function set_custom_yticks_fd(xlim_freq, ylim_freq)
%SET_CUSTOM_YTICKS Customizes Y-axis ticks and limits based on input vectors
%
%   set_custom_yticks(var1, var2, ..., varN)
%
%   Accepts any number of input vectors, computes global min/max,
%   and adjusts Y-axis ticks and limits accordingly.


if nargin < 1
    xlim_freq = [1*1e-6, 20];
elseif nargin < 2
    ylim_freq = [1e-10, 1e-1];
end



ytickangle(90);
ax = gca;
set(ax, 'XScale', 'log')
set(ax, 'YScale', 'log')

ylim(ylim_freq)
xlim(xlim_freq);

x_exp = [floor(log10(xlim_freq(1))), ceil(log10(xlim_freq(2)))];
y_exp = [floor(log10(ylim_freq(1))), ceil(log10(ylim_freq(2)))];
         
x_ticks = 10.^(x_exp(1):1:x_exp(2));        
y_ticks = 10.^(y_exp(1):1:y_exp(2));

dexp = 3;
y_ticks_labeled = 10.^(-12:dexp:3);   

% Remove labels for ticks not in your desired list
set(ax, 'YTick', y_ticks);
y_labels = get(ax, 'YTickLabel');
for i = 1:numel(y_ticks)
    if ~ismember(y_ticks(i), y_ticks_labeled)
        y_labels{i} = '';
    end
end

set(ax, 'XTick', x_ticks)
set(ax, 'YTick', y_ticks, 'YTickLabel', y_labels)

grid off


end


