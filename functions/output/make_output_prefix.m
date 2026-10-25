function prefix=make_output_prefix(params)
% One common non-timestamped prefix for data, figures and video.
    if ~isfield(params,'output_prefix'), name='sim'; else, name=params.output_prefix; end
    assert(ischar(name) && ~isempty(regexp(name,'^[A-Za-z0-9_-]+$','once')), ...
        'output_prefix must contain only letters, digits, underscores or hyphens.');
    if ~exist(params.output_dir,'dir'), mkdir(params.output_dir); end
    base=fullfile(params.output_dir,name); prefix=base; counter=0;
    while ~isempty(dir([prefix,'.mat'])) || ~isempty(dir([prefix,'_*']))
        counter=counter+1; prefix=sprintf('%s_%03d',base,counter);
    end
end
