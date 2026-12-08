function solve_irf_cell(out,base,bank,lambda,elasticity,guess)
% Solve one constant-spread grid cell, using the supplied steady-state guess.
horizon=40;
label=bank+"_L"+round(10*lambda)+"_E"+elasticity;
target=fullfile(out,label);
if isfolder(target), error("Use a fresh attempt directory for "+label); end
mkdir(target);
try
    cfg=base; cfg.scenario=label;
    cfg.parameters(cfg.parameter_names=="lams")=lambda;
    cfg.parameters(cfg.parameter_names=="epss")=1/elasticity;
    cfg.steady_guess=guess;
    cfg.steady_guess(cfg.variable_names=="lam")=lambda;
    cfg.steady_guess(cfg.variable_names=="eps")=1/elasticity;
    eq=paper_model(cfg,fullfile(target,'equilibrium'),1);
    cfg.regime="constant_spread";
    data=paper_model(cfg,fullfile(target,'constant_spread'),1,eq.ss);
    steady=data.ss; names=data.physical_names; model=data.model; dr=data.solved.dr;
    states=dr.order_var(model.nstatic+(1:model.nspred));
    G=dr.ghx(dr.inv_order_var,:); H=dr.ghu(dr.inv_order_var,:);
    shock=find(string(model.exo_names)=="el");
    resp=zeros(numel(steady),horizon+1); resp(:,1)=H(:,shock);
    for t=2:horizon+1, resp(:,t)=G*resp(states,t-1); end
    radius=max(abs(eig(G(states,:))));
    assert(radius<1);
    assert(max(abs(resp(names=="lam",:)-lambda*.1*.9.^(0:horizon)))<1e-10);
    assert(max(abs(resp(names=="xm",:)))<1e-10);
    if bank=="CBANK", assert(max(abs(resp(names=="xn",:)))*10000<1e-10); end
    [valid,restriction]=paper_domain(steady+resp(:,1:horizon),data);
    [ssValid,~]=paper_domain(steady,data); assert(all(ssValid));
    deposits=(100/steady(names=="n"))*resp(names=="n",1:horizon)';
    spread=10000*resp(names=="xn",1:horizon)';
    save(fullfile(target,'completed.mat'),'bank','lambda','elasticity','steady','names','resp','deposits','spread', ...
        'valid','restriction','radius');
    fprintf('GRID_OK %s impact %.13g %.13g invalid %d\n',label,deposits(1),spread(1),nnz(~all(valid,1)));
catch failure
    save(fullfile(target,'failure.mat'),'failure','cfg');
    rethrow(failure);
end
end
