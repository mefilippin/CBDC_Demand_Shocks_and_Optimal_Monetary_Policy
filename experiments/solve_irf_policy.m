function data=solve_irf_policy(config,policy,folder,steady)
config.regime=policy;
if policy=="logit_spread"
    config.parameters(config.parameter_names=="thpx")=75;
    config.parameters(config.parameter_names=="thyx")=10;
end
data=paper_model(config,fullfile(folder,policy),1,steady);
dr=data.solved.dr;
states=dr.order_var(data.model.nstatic+(1:data.model.nspred));
assert(max(abs(eig(dr.ghx(dr.inv_order_var(states),:))))<1-1e-10,'Unstable IRF solution.');
assert(norm(data.ss-steady,Inf)<=1e-12,'Policy changed the steady state.');
end
