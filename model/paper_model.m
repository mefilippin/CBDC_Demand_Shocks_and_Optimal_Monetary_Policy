function data=paper_model(config, destination, order, steady)
% Build a fresh native Dynare package from the one production equation system.
arguments
    config (1,1) struct
    destination (1,1) string
    order (1,1) double {mustBeMember(order,[1,2])}
    steady (:,1) double = zeros(0,1)
end
assert(~isfolder(destination),'Model destination already exists.'); mkdir(destination);
source=fileparts(mfilename('fullpath'));
for file=["model_decls.mod","model_eqs.mod"], copyfile(fullfile(source,file),destination); end
entry='@#define Banks = "'+config.bank+'"'+newline+'@#define Policy = "'+config.regime+'"'+newline+ ...
    '@#include "model_decls.mod"'+newline+'@#include "model_eqs.mod"'+newline;
for j=1:numel(config.parameter_names)
    entry=entry+config.parameter_names(j)+"="+sprintf('%.17g',config.parameters(j))+";"+newline;
end
solve_steady=isempty(steady);
if solve_steady, steady=config.steady_guess; entry=entry+"initval;"+newline;
else, entry=entry+"steady_state_model;"+newline; end
for j=1:numel(config.variable_names), entry=entry+config.variable_names(j)+"="+sprintf('%.17g',steady(j))+";"+newline; end
entry=entry+"end;"+newline;
if solve_steady, entry=entry+"steady(tolf=1e-12,tolx=1e-12);"+newline; end
entry=entry+"shocks;"+newline;
for exo=config.shock_names', entry=entry+"var "+exo+"; stderr 1;"+newline; end
entry=entry+"end;"+newline+"options_.dynatol.f=1e-12;"+newline+ ...
    "set_dynare_threads('sparse_hessian_times_B_kronecker_C',1);"+newline+ ...
    "stoch_simul(order="+order+",pruning,irf=0,nomoments,nofunctions,noprint);"+newline;
fname="paper_"+config.scenario+"_"+config.regime;
fid=fopen(fullfile(destination,fname+".mod"),'w'); assert(fid~=-1); fprintf(fid,'%s',entry); fclose(fid);
old=pwd; restore=onCleanup(@() cd(old)); addpath(destination); cd(destination);
dynare(char(fname+".mod"),'noclearall','nograph');
model=evalin('base','M_'); solved=evalin('base','oo_'); options=evalin('base','options_');
options.nofunctions=1; options.nograph=1; options.verbosity=0; options.noprint=1; options.TeX=0;
data=struct('model',model,'solved',solved,'options',options,'ss',solved.dr.ys, ...
    'physical_names',string(model.endo_names),'info',0);
save(fullfile(destination,'solution.mat'),'data','config');
assert(isequal(string(model.endo_names),config.variable_names));
assert(isequal(string(model.param_names),config.parameter_names));
assert(isequal(model.params,config.parameters));
residual=feval(model.fname+".static_resid",data.ss,solved.exo_steady_state,model.params);
assert(norm(residual,Inf)<=1e-10,'Steady-state residual failed.');
end
