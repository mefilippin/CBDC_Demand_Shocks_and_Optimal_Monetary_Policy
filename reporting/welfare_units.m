function units=welfare_units(tables)
% Consumption compensation at the row's deterministic state; liquidity/labor fixed.
rows=cell(0,17);
for j=1:height(tables.welfare)
    w=tables.welfare(j,:); bank=w.Scenario; policy=w.Policy;
    p=tables.parameters(tables.parameters.Scenario==bank & tables.parameters.Policy==policy,:);
    par=@(name) p.Value(p.Parameter==name);
    a=tables.allocations(tables.allocations.Scenario==bank & tables.allocations.Policy==policy,:);
    c=unique(a.Steady(a.Variable=="c")); z=unique(a.Steady(a.Variable=="z"));
    q=1-par("psii"); sz=par("v")*(z/c)^q/((1-par("v"))+par("v")*(z/c)^q); sc=1-sz;
    assert(par("sig")==1 && par("eh_std")==0);
    for reference=["fixed_rate","constant_spread"]
        r=tables.welfare(tables.welfare.Scenario==bank & tables.welfare.Policy==reference,:);
        assert(w.SteadyWelfare==r.SteadyWelfare);
        delta=w.Correction-r.Correction; log_bundle=(1-par("bet"))/par("hs")*delta;
        bundle=expm1(log_bundle); increment=expm1(q*log_bundle)/sc;
        exists=isfinite(increment) && 1+increment>0; ce=NaN;
        if exists, ce=expm1(log1p(increment)/q); end
        rows(end+1,:)={bank,policy,reference,delta,100*bundle,100*ce,exists,c,z,par("bet"),par("hs"),par("psii"),par("v"),sz,sc,w.SteadyWelfare,w.Correction}; %#ok<AGROW>
    end
end
units=cell2table(rows,VariableNames={'Scenario','Policy','ReferencePolicy','WelfareDifference','BundleEquivalentPercent','ConsumptionEquivalentPercent', ...
    'ConsumptionEquivalentExists','SteadyC','SteadyZ','Beta','Hs','Psi','V','LiquidityWeight','ConsumptionWeight','SteadyWelfare','Correction'});
end
