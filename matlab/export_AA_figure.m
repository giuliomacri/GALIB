function export_AA_figure(fig, filename, wcm, hcm, fontsize, export_flag)
%EXPORT_AA_FIGURE Export a figure formatted for Astronomy & Astrophysics.

% --- Handle Defaults ---
if nargin < 3 || isempty(wcm), wcm = 18.0; end
if nargin < 4 || isempty(hcm), hcm = 25.0; end
if nargin < 5 || isempty(fontsize), fontsize = 8; end
if nargin < 6 || isempty(export_flag), export_flag = false; end

filename = [filename run_tag()];    % append the run configuration tag

%% ---- Parse fontsize ----
if isnumeric(fontsize)
    fs.axes     = fontsize;
    fs.labels   = fontsize;
    fs.title    = fontsize;
    fs.legend   = fontsize;
    fs.colorbar = fontsize;
elseif isstruct(fontsize)
    fields = fieldnames(fontsize);
    
    % 1. Determine the baseline font size
    if isempty(fields)
        base_size = 8; % Absolute fallback if an empty struct is passed
    else
        % Use the first provided field's value as the baseline
        base_size = fontsize.(fields{1}); 
    end
    
    % 2. Initialize the complete struct with this new baseline
    fs = struct('axes', base_size, 'labels', base_size, ...
                'title', base_size, 'legend', base_size, 'colorbar', base_size);
                
    % 3. Overwrite with any specific fields provided
    for k = 1:length(fields)
        fs.(fields{k}) = fontsize.(fields{k});
    end
else
    error('fontsize must be a numeric scalar or a struct')
end

%% ---- Format figure and paper size ----
set(fig, 'PaperUnits', 'centimeters');
set(fig, 'PaperSize', [wcm hcm]);
set(fig, 'PaperPosition', [0 0 wcm hcm]);
set(fig, 'Color', 'w'); % white background


% Apply Fonts using the 'fs' struct 
% 1. Baseline: apply axes font size to everything as a catch-all
set(findall(fig, '-property', 'FontSize'), 'FontSize', fs.axes);

% 2. Overrides: apply specific structural elements
ax_list = findall(fig, 'Type', 'axes');
for k = 1:length(ax_list)
    set(ax_list(k).XLabel, 'FontSize', fs.labels);
    set(ax_list(k).YLabel, 'FontSize', fs.labels);
    set(ax_list(k).ZLabel, 'FontSize', fs.labels);
    set(ax_list(k).Title,  'FontSize', fs.title);
end

% Set Legend and Colorbar explicitly
set(findall(fig, 'Type', 'legend'), 'FontSize', fs.legend);
set(findall(fig, 'Type', 'colorbar'), 'FontSize', fs.colorbar);

% !
set(fig, 'Units', 'centimeters');
set(fig, 'Position', [5, 5, wcm, hcm]); % [left, bottom, width, height]

drawnow

pause(1.0)

drawnow

%% ---- Export ----
% A destroyed or never-created handle must not reach exportgraphics/savefig:
% savefig errors out with "H must be an array of handles to valid figures",
% which aborts the whole run from inside a plotting helper.
if ~isgraphics(fig, 'figure')
    warning('export_AA_figure:invalidHandle', ...
            'not a valid figure handle, ''%s'' was not written', filename);
    return
end

if export_flag
    % Save as vector PDF
    exportgraphics(fig, [filename, '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'none');

    % Save as MATLAB .fig file.  Off by default: for the tiled time series
    % these run to hundreds of MB each, and savefig's HDF5 writer floods the
    % console with
    %     Caught "std::exception" ... The parent object contains a child
    %     with the same name already.
    % while serializing them.  Turn on for a single session with
    %     setappdata(0, 'TRIBITES_SAVEFIG', true)
    save_fig = getappdata(0, 'TRIBITES_SAVEFIG');
    if ~isempty(save_fig) && save_fig
        savefig(fig, [filename, '.fig']);
    end
end

end



%% working example:
%export_AA_figure(gcf,'ganymede_convergence_3it',sp.dim.wcm_half, sp.dim.hcm_half_4, 8, true)

% OLD
%{
function export_AA_figure(fig, filename, wcm, hcm, fontsize, export_flag)
%EXPORT_AA_FIGURE Export a figure formatted for Astronomy & Astrophysics.
%
%    
%   See: https://www.aanda.org/for-authors/latex-issues/figures
%
%   Inputs:
%     fig_handle      - figure handle (e.g., fig_tiled_cd)
%     filename        - output filename (without extension)
%     wps             - paper width in cm (default: 18.4)
%     hps             - paper height in cm (default: 25)
%     fontsize        - font size (default: 9 pt)
%     use_export_fig  - boolean, if true uses `export_fig`, otherwise `exportgraphics`
%
%   Example:
%     export_AA_figure(gcf, 'figure1', 18.0, 25.0, 9, true);

    if nargin < 3 || isempty(wcm), wcm = 18.0; end
    if nargin < 4 || isempty(hcm), hcm = 25; end
    if nargin < 5 || isempty(fontsize), fontsize = 8; end
    if nargin < 6 || isempty(export_flag), export_flag = false; end

    % Format paper size
    set(fig, 'PaperUnits', 'centimeters');
    set(fig, 'PaperSize', [wcm hcm]);
    set(fig, 'PaperPosition', [0 0 wcm hcm]);  
    set(fig, 'Color', 'w'); %white background

    set(findall(fig,'-property','FontSize'),'FontSize',fontsize) 
  
    set(fig, 'Units', 'centimeters');
    set(fig, 'Position', [5, 5, wcm, hcm]);  % [left, bottom, width, height]

    % set(findall(fig, '-property', 'FontName'), 'FontName', 'Latin Modern Roman'); warning("font modified")
    % pause(1.0)

    % set(fig, 'Renderer', 'opengl');

    % Determine export method
    if export_flag
        % Save as MATLAB .fig file
        savefig(fig, [filename, '.fig']);
        exportgraphics(fig, [filename, '.pdf'], 'ContentType', 'vector', 'BackgroundColor', 'none');
        %print(fig, [filename, '.pdf'], '-dpdf', '-vector');  % gives 2400x3600 pixels at 300 DPI
    end
end



%fprintf('Using exportgraphics for "%s"\n', filename);
% exportgraphics(fig, [filename, '.pdf'], 'ContentType', 'vector');
% exportgraphics(fig, [filename, '.png'], 'Resolution', 300);
%print(fig, [filename, '.pdf'], '-dpdf', '-vector');  % gives 2400x3600 pixels at 300 DPI
%}