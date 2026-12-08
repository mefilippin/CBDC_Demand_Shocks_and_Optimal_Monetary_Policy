function setup_paper_dynare()
% Child MATLAB processes inherit the installation selected by the caller.
folder = getenv('CBDC_DYNARE_PATH');
if isempty(folder), folder = 'C:/dynare/7.1/matlab'; end
assert(isfile(fullfile(folder,'dynare_config.m')), ...
    'Set CBDC_DYNARE_PATH to the matlab folder in your Dynare installation.');
addpath(folder);
dynare_config;
end
