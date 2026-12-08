function fit = recover_calibration(modelDir,modelFolder,dynarePath)
% Solve the baseline targets using the same static equations as the model.
source=load(fullfile(modelDir,"inputs.mat"),"inputs");
base=source.inputs.MBANK_base;
names=string(base.parameter_names(:));
values=base.parameters(:);
par=@(name) values(names==name);
targets=["l";"kb_k";"r_n";"z_y";"g_y"];
requested=[1/3;.30;.1945;1.04;.20];
fitted=["xii";"eq";"phii";"v";"gs"];
% The reserve FOC identifies unit bank cost at the target reserve ratio.
rn=requested(3);
mum=par("lams")*(par("xrs")*rn/(par("vphi")-1)+rn*par("mur"));
% Smets and Wouters (2007), US price markup: lagged innovation enters negatively.
rhoSW=.90; maSW=.74; sdSW=.0014;
varianceSW=sdSW^2*(1+maSW^2-2*rhoSW*maSW)/(1-rhoSW^2);
rho=par("rhet"); beta=par("bet"); theta=par("the"); eta=par("etas");
loading=eta/(1-eta)*(1-theta)/theta*(1-beta*theta*rho);
sd=sqrt(varianceSW*(1-rho^2))/abs(loading);
applied=round(sd,3);
varianceModel=(loading*sd)^2/(1-rho^2);
assert(abs(varianceModel-varianceSW)<1e-18);
fit.costPush=table(rhoSW,maSW,sdSW,varianceSW,beta,theta,eta,rho,loading,sd,applied,varianceModel, ...
    (loading*applied)^2/(1-rho^2),'VariableNames',["SWPersistence","SWMovingAverage","SWInnovationSD", ...
    "TargetVariance","Beta","CalvoTheta","Eta","ModelPersistence","Loading","ImpliedSD", ...
    "AppliedSD","VarianceBeforeRounding","VarianceAfterRounding"]);
values(names=="mum")=mum; values(names=="eet_std")=applied;
fixed=~ismember(names,fitted);
mkdir(modelFolder);
copyfile(fullfile(modelDir,"calibrate_targets.mod"),modelFolder);
for file=["model_decls.mod","model_eqs.mod"]
    copyfile(fullfile(modelDir,file),modelFolder);
end
writelines(compose("%s=%.17g;",[names(fixed);targets],[values(fixed);requested]),fullfile(modelFolder,"given.inc"));
old=pwd; back=onCleanup(@() cd(old)); addpath(dynarePath); cd(modelFolder);
dynare('calibrate_targets.mod','noclearall','nograph');
model=evalin('base','M_'); result=evalin('base','oo_');
ss=@(name) result.steady_state(strcmp(model.endo_names,name));
hours=model.params(strcmp(model.param_names,'l'));
actual=[hours;ss("kb")/ss("k");ss("r")/ss("n");ss("z")/ss("y");ss("g")/ss("y")];
residual=calibrate_targets.static_resid(result.steady_state,zeros(model.exo_nbr,1),model.params);
fit.maxResidual=norm(residual,Inf);
assert(fit.maxResidual<1e-10 && max(abs(actual-requested))<1e-10);
assert(abs(mum-par("lams")*(ss("ome")+ss("zet")*par("mur")))<1e-12);
fit.targets=table(targets,requested,actual,actual-requested,VariableNames=["Target","Requested","Recovered","Error"]);
fit.parameters=table([fitted;"mum";"eet_std"],[arrayfun(ss,fitted);mum;applied],VariableNames=["Parameter","Recovered"]);
end
