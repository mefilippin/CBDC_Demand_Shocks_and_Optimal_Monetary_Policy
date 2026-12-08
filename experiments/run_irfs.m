function run_irfs(work,scenario,inputFile)
% Save the first-order IRFs in levels and percent of the steady state.
arguments
    work (1,1) string
    scenario (1,1) string
    inputFile (1,1) string
end
setup_paper_dynare;
folder=fullfile(work,"runs","irf_"+scenario);
config=baseline_settings(scenario,"irf",inputFile);
eq=paper_model(config,fullfile(folder,"equilibrium"),1);
shocks=["el","ee","ea","eet","eg"];
if contains(scenario,"_eps_")
    shocks="ee";
elseif ~endsWith(scenario,"_base")
    shocks="el";
end
tables.irfs=table();
for policy=["fixed_rate","constant_spread","logit_spread"]
    data=solve_irf_policy(config,policy,folder,eq.ss);
    for shock=shocks
        innovations=zeros(41,data.model.exo_nbr);
        innovations(1,strcmp(data.model.exo_names,shock))=1;
        native=simult_(data.model,data.options,data.ss,data.solved.dr,innovations,1);
        response=native(:,2:41)-data.ss;
        names=data.physical_names;
        states=["lam","eps","a","etta","g"];
        state=names==states(["el","ee","ea","eet","eg"]==shock);
        sd=data.model.params(strcmp(data.model.param_names,shock+"_std"));
        assert(abs(response(state,1)-data.ss(state)*sd)<1e-10,'Unexpected shock amplitude.');
        if policy=="constant_spread"
            assert(max(abs(response(names=="xm",:)))<1e-10);
        elseif policy=="fixed_rate"
            assert(max(abs(response(names=="Rm",:)))<1e-10);
        else
            bond=response(names=="R",:)/data.ss(names=="R");
            cbdc=response(names=="Rm",:)/data.ss(names=="Rm");
            share=config.parameters(config.parameter_names=="xms")*75/1.5;
            assert(max(abs(cbdc-(1-share)*bond))<1e-10);
        end
        variables=repelem(data.physical_names,40);
        quarters=repmat((1:40)',numel(data.ss),1);
        levels=reshape(response.',[],1);
        steady=repelem(data.ss,40);
        rows=table(repmat(scenario,size(levels)),repmat(policy,size(levels)),repmat(shock,size(levels)), ...
            variables,quarters,levels,steady,100*levels./steady, ...
            VariableNames=["Scenario","Policy","Shock","Variable","Quarter","LevelResponse","SteadyLevel","PercentSteady"]);
        tables.irfs=[tables.irfs;rows];
    end
end
save(fullfile(folder,"results.mat"),"tables");
end
