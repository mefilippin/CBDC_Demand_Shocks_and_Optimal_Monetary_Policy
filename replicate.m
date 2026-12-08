function out = replicate(dynarePath)
% Fit the calibration, solve the paper and write the submitted exhibits.
arguments
    dynarePath (1,1) string = "C:/dynare/7.1/matlab"
end
root=string(fileparts(mfilename('fullpath')));
model=fullfile(root,"model");
experiments=fullfile(root,"experiments");
reporting=fullfile(root,"reporting");
out=fullfile(root,"results");
assert(~isfolder(out),'Move your previous results folder before running again.');
assert(ispc && isfile(fullfile(dynarePath,"dynare_config.m")), ...
    'Pass the MATLAB folder of your Windows Dynare 7.1 installation.');
assert(license('test','Optimization_Toolbox'),'Optimization Toolbox is required.');
oldPath=path; restore=onCleanup(@() path(oldPath));
oldDynare=getenv('CBDC_DYNARE_PATH');
restoreDynare=onCleanup(@() setenv('CBDC_DYNARE_PATH',oldDynare));
setenv('CBDC_DYNARE_PATH',dynarePath);
addpath(model,experiments,reporting);
work=string(tempname); mkdir(work);
fprintf('Model working folder and worker logs: %s\n',work);

% Workers share a run-specific input file. Never modify the distributed inputs.
fit=recover_calibration(model,fullfile(work,"calibration"),dynarePath);
inputFile=fullfile(work,"inputs.mat"); copyfile(fullfile(model,"inputs.mat"),inputFile);
saved=load(inputFile,"inputs"); inputs=saved.inputs;
for bank=["MBANK_base","CBANK_base"]
    config=inputs.(bank);
    [found,idx]=ismember(fit.parameters.Parameter,config.parameter_names);
    assert(all(found) && all(isnan(config.parameters(idx))));
    config.parameters(idx)=fit.parameters.Recovered;
    inputs.(bank)=config;
end
save(inputFile,"inputs","-append");
dirs=join(arrayfun(@matlab_expression,[model,experiments,reporting]),",");
worker=@(command,task) invoke_matlab(work,"addpath("+dirs+"); "+command,task);
run_policy_experiments(work,inputFile,worker);
data=collect_paper_data(work);
[data.impact,data.gridPaths,data.rankings]=run_grid(work,inputFile,worker);
data.psi=run_psi_irfs(fullfile(work,"psi"),inputFile);
data.calibration=fit;
staging=fullfile(work,"exhibits"); mkdir(staging);
render_exhibits(data,staging);
[ok,msg]=mkdir(out);
assert(ok && isempty(msg),'Results destination already exists or is inaccessible: %s',out);
copyfile(fullfile(staging,"*"),out);
fprintf('Paper results: %s\n',out);
end
