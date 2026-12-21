function t = run_tag(varargin)
%RUN_TAG  Get or set the tag appended to every exported filename.
%   run_tag(cfg)  -> build and store the tag from the configuration
%   t = run_tag()  -> return the stored tag ('' if never set)

    if nargin == 0
        t = getappdata(0, 'TRIBITES_RUNTAG');
        if isempty(t), t = ''; end
        return
    end

    cfg   = varargin{1};
    parts = {};

    parts{end+1} = sprintf('pm%d', cfg.param_mode);


    if any(strcmp(cfg.vars_to_correct, 'h2'))
        parts{end+1} = 'h2';
    else
        parts{end+1} = 'noh2';
    end

    if isfield(cfg, 'add_timestamp') && cfg.add_timestamp
        parts{end+1} = datestr(now, 'yymmdd_HHMM');
    end

    t = ['_' strjoin(parts, '_')];
    setappdata(0, 'TRIBITES_RUNTAG', t);
end