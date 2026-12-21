function plot_correlation_matrix(CorrMat, satellite_str, export_flag, mask_solve, all_var_labels, sp)
    % plotCovariance  Visualize an n×n covariance matrix with labels
    %
    %   plot_correlation_matrix(Cov, sat_str, flag, mask_solve)
    %
    % Inputs:
    %   mask_solve: 1x13 logical array indicating which variables are present.
    
    if  nargin < 3
        export_flag = false;
    end
                  
    n = size(CorrMat,1);
    
    % --- Determine Labels based on mask_solve ---
    if nargin >= 4 && ~isempty(mask_solve)
        % 1. Use the logical mask to filter the full list
        labels = all_var_labels(mask_solve);
        
        % Safety check: Ensure the mask matches the matrix dimensions
        if length(labels) ~= n
            warning('Number of true elements in mask_solve (%d) does not match matrix size (%d).', length(labels), n);
        end
    else
        % 2. Fallback: Trim or extend labels blindly (Original Logic)
        if n <= numel(all_var_labels)
            labels = all_var_labels(1:n);
        else
            labels = [all_var_labels, arrayfun(@(k) sprintf('x%d',k), ...
                                            (numel(all_var_labels)+1):n, 'UniformOutput', false)];
        end
    end

    % --- Plot heatmap ---
    fig_name = figure(101);
    % Clear figure to prevent overwriting issues if called in a loop
    clf(fig_name);
    
    h = heatmap(CorrMat, Interpreter="latex"); 
    
    % Colormap
    h.Colormap = sky;
    h.ColorbarVisible = 'on';
    
    % Apply Labels
    h.XDisplayLabels = labels;
    h.YDisplayLabels = labels;
    
    % Constrain Colorbar Range ---
    h.ColorLimits = [-1, 1]; 

    % Format Cell Values
    h.CellLabelFormat = '%.3f';
    
    % --- Improve readability for large matrices ---
    if n > 20
        h.CellLabelColor = 'none';
    end
    
    % --- Add Colorbar Label (The Workaround) ---
    % MATLAB hides the colorbar inside HeatmapChart objects.
    % We convert to struct to expose it, temporarily suppressing the warning.
    warning('off', 'MATLAB:structOnObject');
    hs = struct(h);
    hs.Colorbar.Label.String = 'Correlation'; 
    hs.Colorbar.Label.Interpreter = 'latex'; % Matches your heatmap interpreter
    hs.Colorbar.Label.FontSize = 12;
    warning('on', 'MATLAB:structOnObject');


    %% Export
    if export_flag

        AR = 3/2;
        wcm = sp.dim.wcm_half;
        hcm = wcm /AR;
        fontsize = sp.dim.fontsize;
        
        images_subfolder = 'images/';
        if ~exist(images_subfolder, 'dir')
            mkdir(images_subfolder);
        end
        filename = fullfile(images_subfolder, sprintf('%s_correlation', satellite_str));
        
        % Ensure this custom function exists in your path
        export_AA_figure(fig_name, filename, wcm, hcm, fontsize, export_flag);
    end
end
%{
function plot_correlation_matrix(CorrMat, satellite_str, export_flag, mask_solve, all_var_labels)
    % plotCovariance  Visualize an n×n covariance matrix with labels
    %
    %   plot_correlation_matrix(Cov, sat_str, flag, mask_solve)
    %
    % Inputs:
    %   mask_solve: 1x13 logical array indicating which variables are present.
    
    if  nargin < 3
        export_flag = false;
    end
                  
    n = size(CorrMat,1);
    
    % --- Determine Labels based on mask_solve ---
    if nargin >= 4 && ~isempty(mask_solve)
        % 1. Use the logical mask to filter the full list
        labels = all_var_labels(mask_solve);
        
        % Safety check: Ensure the mask matches the matrix dimensions
        if length(labels) ~= n
            warning('Number of true elements in mask_solve (%d) does not match matrix size (%d).', length(labels), n);
        end
    else
        % 2. Fallback: Trim or extend labels blindly (Original Logic)
        if n <= numel(all_var_labels)
            labels = all_var_labels(1:n);
        else
            labels = [all_var_labels, arrayfun(@(k) sprintf('x%d',k), ...
                                            (numel(all_var_labels)+1):n, 'UniformOutput', false)];
        end
    end

    % --- Plot heatmap ---
    fig_name = figure(101);
    % Clear figure to prevent overwriting issues if called in a loop
    clf(fig_name);
    
    h = heatmap(CorrMat, Interpreter="latex"); 
    
    % Colormap
    h.Colormap = sky;
    h.ColorbarVisible = 'on';

    % Apply Labels
    h.XDisplayLabels = labels;
    h.YDisplayLabels = labels;
    
    % Constrain Colorbar Range ---
    h.ColorLimits = [-1, 1]; 

    % Format Cell Values
    h.CellLabelFormat = '%.3f';
    
    % --- Improve readability for large matrices ---
    if n > 20
        h.CellLabelColor = 'none';
    end
    


    %% Export
    if export_flag
        AR = 3/2;
        wcm = 18.0;
        hcm = wcm /AR;
        fontsize = 12;
       
        images_subfolder = 'images/';
        if ~exist(images_subfolder, 'dir')
            mkdir(images_subfolder);
        end
        filename = fullfile(images_subfolder, sprintf('%s_correlation', satellite_str));
        
        % Ensure this custom function exists in your path
        export_AA_figure(fig_name, filename, wcm, hcm, fontsize, export_flag);
    end
end
%}