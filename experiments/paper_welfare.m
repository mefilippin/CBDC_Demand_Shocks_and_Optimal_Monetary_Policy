function paper_welfare(batch_dir, scenario, exercise, mode, inputFile)
% Accepted-policy replay or explicit new searches, with full matched diagnostics.
arguments
    batch_dir (1,1) string
    scenario (1,1) string
    exercise (1,1) string {mustBeMember(exercise,["fixed_bond","joint"])}
    mode (1,1) string {mustBeMember(mode,["replay","search"])}
    inputFile (1,1) string = fullfile(fileparts(mfilename('fullpath')),'inputs','accepted_v1.mat')
end
setup_paper_dynare;
output=fullfile(batch_dir,'runs',exercise+"_"+scenario); assert(~isfolder(output)); mkdir(output);
input=load(inputFile);
config=baseline_settings(scenario,"welfare",inputFile); metadata=struct('scenario',scenario,'exercise',exercise,'mode',mode,'baseline_id',"baseline_research_v1",'input_id',"accepted_v1",'seed',1301,'pairs',128,'horizon',800);
seed_scenario=scenario;
epsilon_case=contains(scenario,"_eps_");
if epsilon_case, seed_scenario=extractBefore(scenario,'_')+"_base"; end
metadata.seed_scenario=seed_scenario;
search_bond=exercise=="fixed_bond" && mode=="search";
if search_bond && ~epsilon_case
    config=paper_policy(config,"fixed_rate",[1.5;.2;.5;1;1]);
end
save(fullfile(output,'metadata.mat'),'metadata'); checks=cell(0,4); tables=struct;
try
    equilibrium=paper_model(config,fullfile(output,'equilibrium'),2);
    rng(metadata.seed,'twister'); E=randn(7,metadata.pairs,metadata.horizon); E([1,7],:,:)=0; E(:,:,1)=0;
    save(fullfile(output,'draws.mat'),'E');
    for policy=["fixed_rate","constant_spread","logit_spread"]
        row=input.policies(input.policies.Scenario==seed_scenario & input.policies.Exercise==exercise & input.policies.Regime==policy,:);
        theta=[row.BondPi;row.BondY;row.RhoR;row.PhiPi;row.PhiY];
        if search_bond && policy~="fixed_rate"
            theta(1:3)=common_bond;
        elseif search_bond && ~epsilon_case
            theta(1:3)=[1.5;.2;.5];
        end
        applied=paper_policy(config,policy,theta);
        directory=fullfile(output,policy); status="completed"; message="";
        try
            if mode=="search" && (exercise=="joint" || policy~="constant_spread")
                template=paper_model(applied,fullfile(output,"template_"+policy),2,equilibrium.ss);
                search_dir=fullfile(output,"search_"+policy); mkdir(search_dir);
                if exercise=="fixed_bond" && policy=="logit_spread"
                    points=input.starts.(seed_scenario).spread; warm=cell(size(points,1),6);
                    for j=1:size(points,1)
                        d=template; names=string(d.model.param_names);
                        d.model.params(names=="thpx")=points(j,1); d.model.params(names=="thyx")=points(j,2);
                        d=paper_solve(d); assert(d.info(1)==0);
                        value=.5*d.solved.dr.ghs2(d.solved.dr.inv_order_var(d.physical_names=="U"));
                        warm(j,:)={scenario,"start_"+j,points(j,1),points(j,2),value,"accepted_search_start"};
                    end
                    warm=cell2table(warm,VariableNames={'Scenario','Policy','PhiPi','PhiY','Correction','Source'});
                    [search,spread]=paper_spread_search(template,scenario,search_dir,warm); theta(4:5)=spread;
                elseif search_bond && endsWith(scenario,"_base")
                    [search,bond]=paper_baseline_bond_search(template,scenario,search_dir);
                    theta(1:3)=bond;
                else
                    [search,found]=paper_joint_search(template,scenario,policy,search_dir,input.starts.(seed_scenario).(policy));
                    theta(1:3)=found(1:3); if policy=="logit_spread", theta(4:5)=found(4:5); end
                end
                record(policy+".search_checks",double(~all(search.search_checks.Passed)),0);
                applied=paper_policy(config,policy,theta);
            end
            if search_bond && policy=="fixed_rate", common_bond=theta(1:3); end
            data=paper_model(applied,fullfile(directory,'model'),2,equilibrium.ss);
            moments=paper_moments(data,metadata.horizon);
            record(policy+".utility_reconstruction",moments.reconstruction_error,1e-9);
            record(policy+".steady_utility_reconstruction",moments.steady_reconstruction_error,1e-9);
            [simulation,snapshots,evidence,domain,minima,path_checks]=paper_paths(data,moments,E);
            for j=1:height(path_checks)
                record(policy+"."+path_checks.Check(j),path_checks.Error(j),path_checks.Tolerance(j));
            end
            physical=paper_allocation_moments(data,moments,metadata.horizon); rows=cell(0,7);
            for date=[0,1,4,20,100,250,500,799]
                means=data.ss+physical.mean(:,date+1); [valid,labels]=paper_domain(means,data);
                failures="none"; if any(~valid), failures=join(labels(~valid),';'); end
                for variable=["c","z","m","n","r","s","xm"]
                    id=data.physical_names==variable;
                    rows(end+1,:)={date,variable,data.ss(id),means(id),sqrt(physical.variance(id,date+1)),all(valid),failures}; %#ok<AGROW>
                end
            end
            allocations=cell2table(rows,VariableNames={'Date','Variable','Steady','ExpectedLevel','FirstOrderSD','DomainPassed','Failures'});
            model=data.model; n=model.endo_nbr;
            jac=feval(model.fname+".dynamic_g1",repmat(data.ss,3,1),data.solved.exo_steady_state,model.params,data.ss, ...
                model.dynamic_g1_sparse_rowval,model.dynamic_g1_sparse_colval,model.dynamic_g1_sparse_colptr);
            selector=zeros(numel(moments.rule.ids),n); selector(:,moments.rule.ids)=eye(numel(moments.rule.ids));
            lead=full(jac(:,2*n+(1:n)));
            reciprocal=rcond(full(jac(:,n+(1:n)))+lead+lead*moments.rule.G*selector);
            welfare=table(moments.correction,moments.finite,moments.correction-moments.finite,moments.state_radius,moments.root_distance, ...
                reciprocal,moments.preference.beta,data.ss(data.physical_names=="U"),VariableNames={'Correction','FiniteCorrection','TailCorrection','StateRadius','RootDistance','RiskReciprocalCondition','Beta','SteadyWelfare'});
            append('welfare',welfare,policy); append('simulation',simulation,policy);
            record_welfare_probes(data,moments,snapshots,policy,@append,@record);
            append('domain',domain,policy); append('minima',minima,policy); append('allocations',allocations,policy);
            append('parameters',table(string(data.model.param_names),data.model.params,VariableNames={'Parameter','Value'}),policy);
            append('selection',table(theta(1),theta(2),theta(3),theta(4),theta(5),.5,VariableNames={'BondPi','BondY','RhoR','PhiPi','PhiY','RhoX'}),policy);
            save(fullfile(directory,'solution.mat'),'data','applied');
            save(fullfile(directory,'evidence.mat'),'moments','physical','snapshots','evidence','-v7.3');
            fprintf('PAPER_POLICY_DONE %s %s %s\n',exercise,scenario,policy);
        catch failure
            if ~isfolder(directory), mkdir(directory); end
            save(fullfile(directory,'failure.mat'),'failure','applied'); status="failed"; message=string(failure.message);
        end
        record(policy+".completed",double(status~="completed"),0);
        append('case_status',table(status,message,VariableNames={'Status','Message'}),policy);
        save(fullfile(output,'partial.mat'),'tables','metadata','checks');
    end
    tables.checks=cell2table(checks,VariableNames={'Check','Error','Tolerance','Passed'});
    save(fullfile(output,'results.mat'),'tables','metadata'); save(fullfile(output,'numerical_done.mat'),'metadata');
    if all(tables.checks.Passed), save(fullfile(output,'completed.mat'),'metadata'); end
catch failure
    save(fullfile(output,'failure.mat'),'failure','metadata','checks'); rethrow(failure);
end
    function append(field,value,policy)
        value=addvars(value,repmat(scenario,height(value),1),repmat(policy,height(value),1),'Before',1,'NewVariableNames',{'Scenario','Policy'});
        if isfield(tables,field), tables.(field)=[tables.(field);value]; else, tables.(field)=value; end
    end
    function record(label,error,tolerance)
        checks(end+1,:)={label,error,tolerance,isreal(error) && isfinite(error) && error<=tolerance};
    end
end
