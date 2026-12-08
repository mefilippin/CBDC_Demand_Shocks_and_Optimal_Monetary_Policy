function impact=run_psi_irfs(folder,inputFile)
% Solve each bank outwards from its baseline psi, holding v fixed.
setup_paper_dynare;
impact=table();
for bank=["MBANK","CBANK"]
    base=baseline_settings(bank+"_base","irf",inputFile);
    index=base.parameter_names=="psii";
    baseline=base.parameters(index);
    alternatives=[1.5,2,3,7,10,20];
    branches={[baseline,sort(alternatives(alternatives<baseline),'descend')],alternatives(alternatives>baseline)};
    guess=base.steady_guess;
    for branch=1:2
        if branch==2, guess=baselineSteady; end
        for psi=branches{branch}
            config=base;
            config.parameters(index)=psi;
            config.steady_guess=guess;
            tag=replace(string(psi),".","p");
            if psi==baseline, tag="base"; end
            config.scenario=bank+"_psi_"+tag;
            target=fullfile(folder,config.scenario);
            eq=paper_model(config,fullfile(target,"equilibrium"),1);
            guess=eq.ss;
            if psi==baseline, baselineSteady=eq.ss; end
            for policy=["fixed_rate","constant_spread","logit_spread"]
                data=solve_irf_policy(config,policy,target,eq.ss);
                dr=data.solved.dr;
                shock=strcmp(data.model.exo_names,"el");
                response=dr.ghu(dr.inv_order_var,shock);
                names=data.physical_names;
                assert(all(paper_domain(data.ss,data)),'Invalid steady state in psi sensitivity.');
                sd=data.model.params(strcmp(data.model.param_names,"el_std"));
                assert(abs(response(names=="lam")-data.ss(names=="lam")*sd)<1e-10);
                if policy=="constant_spread", assert(abs(response(names=="xm"))<1e-10); end
                if bank=="CBANK", assert(abs(10000*response(names=="xn"))<1e-10); end
                percent=100*response./data.ss;
                row=table(bank,psi,psi==baseline,policy,data.model.params(strcmp(data.model.param_names,"v")), ...
                    10000*response(names=="xn"),percent(names=="n"),percent(names=="m"),percent(names=="z"),percent(names=="c"), ...
                    VariableNames=["Bank","Psi","Baseline","Regime","v","SpreadImpactBP","DepositsImpactPct", ...
                    "CBDCImpactPct","LiquidityImpactPct","ConsumptionImpactPct"]);
                impact=[impact;row]; %#ok<AGROW>
            end
        end
    end
end
writetable(impact,fullfile(folder,"psi_impact.csv"));
end
