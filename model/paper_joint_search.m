function [tables,theta] = paper_joint_search(template, scenario, policy, output, warm)
% Joint normalized-coordinate search; all failures and starts remain evidence.
pnames=string(template.model.param_names);
labels=["thp","thy","rhR","thpx","thyx"];
dimensions=3; if policy=="logit_spread", dimensions=5; end
pids=arrayfun(@(s) find(pnames==s),labels(1:dimensions));
lower=[1.01;0;0;0;0]; upper=[4;4;.99;600;50];
lower=lower(1:dimensions); upper=upper(1:dimensions); scale=upper-lower;
uid=find(template.physical_names=="U");
rows=cell(0,18); starts=cell(0,20); checks=cell(0,6);
phase="warm"; start_id=0; center=0;
for j=1:size(warm,1), evaluate(warm(j,1:dimensions)'); end
e=records(); assert(any(e.Accepted),'No eligible warm policy.');
center=e.Correction(find(e.Accepted,1)); warm_values=e.Correction(e.Accepted);
axis=linspace(0,1,5); if dimensions==5, axis=[0,.5,1]; end
grid=cell(1,dimensions); [grid{:}]=ndgrid(axis);
points=zeros(numel(grid{1}),dimensions);
for j=1:dimensions, points(:,j)=grid{j}(:); end
rng(2201,'twister'); random_points=rand(256,dimensions);
phase="grid";
for j=1:size(points,1), evaluate(lower+scale.*points(j,:)'); end
phase="random";
for j=1:size(random_points,1), evaluate(lower+scale.*random_points(j,:)'); end
e=records(); ranked=sortrows(e(e.Accepted,:),'Correction','descend');
coordinates=[ranked.BondPi,ranked.BondY,ranked.RhoR,ranked.PhiPi,ranked.PhiY];
coordinates=(coordinates(:,1:dimensions)-lower')./scale';
warm_units=(warm(:,1:dimensions)-lower')./scale';
seeds=coordinates(1:min(12,height(ranked)),:);
separated=zeros(0,dimensions);
for j=1:size(coordinates,1)
    if isempty(separated) || all(vecnorm(separated-coordinates(j,:),2,2)>.2)
        separated(end+1,:)=coordinates(j,:); %#ok<AGROW>
    end
    if size(separated,1)==8, break; end
end
seeds=unique([seeds;warm_units;separated],'rows','stable');
settings=optimoptions('fmincon','Algorithm','sqp','Display','off','FiniteDifferenceType','central', ...
    'FiniteDifferenceStepSize',1e-5,'TypicalX',ones(dimensions,1),'OptimalityTolerance',1e-8, ...
    'StepTolerance',1e-8,'ConstraintTolerance',1e-10,'MaxIterations',200,'MaxFunctionEvaluations',4000);
phase="joint_sqp";
for k=1:size(seeds,1)
    start_id=k; initial=seeds(k,:)'; final=NaN(dimensions,1);
    fval=NaN; flag=NaN; iterations=NaN; calls=NaN; optimality=NaN;
    try
        [final,fval,flag,details]=fmincon(@unit_objective,initial,[],[],[],[],zeros(dimensions,1),ones(dimensions,1),[],settings);
        iterations=details.iterations; calls=details.funcCount; optimality=details.firstorderopt; message=string(details.message);
    catch failure
        message=string(failure.identifier)+": "+string(failure.message);
        save(fullfile(output,"start_failure_"+k+".mat"),'failure','initial');
    end
    a=zeros(5,1); b=NaN(5,1); a(1:dimensions)=lower+scale.*initial; b(1:dimensions)=lower+scale.*final;
    starts(end+1,:)=[{scenario,policy,k},num2cell(a'),num2cell(b'),{fval,flag,iterations,calls,optimality,message,dimensions}]; %#ok<AGROW>
    checkpoint();
end
e=records(); eligible_table=e(e.Accepted,:); [~,j]=max(eligible_table.Correction); best=eligible_table(j,:);
theta=[best.BondPi;best.BondY;best.RhoR;best.PhiPi;best.PhiY];
phase="replay"; start_id=0; evaluate(theta(1:dimensions));
check("selected_replay",abs(rows{end,11}-best.Correction),1e-10);
check("bounds",max([0;lower-theta(1:dimensions);theta(1:dimensions)-upper]),0);
check("dominates_warm",max(0,max(warm_values)-best.Correction),1e-10);
check("selected_best",max(0,max(eligible_table.Correction)-best.Correction),1e-10);
tables=struct('evaluations',records(),'optimizer_starts',start_table());
tables.selection=table(scenario,policy,theta(1),theta(2),theta(3),theta(4),theta(5),.5,best.Correction, ...
    best.RiskReciprocalCondition,best.StateRadius,best.RootDistance,best.OriginDomainPassed, ...
    VariableNames={'Scenario','Policy','BondPi','BondY','RhoR','PhiPi','PhiY','RhoX','Correction', ...
    'RiskReciprocalCondition','StateRadius','RootDistance','OriginDomainPassed'});
tables.search_checks=cell2table(checks,VariableNames={'Scenario','Policy','Check','Error','Tolerance','Passed'});
save(fullfile(output,'search.mat'),'tables','theta','settings','axis','lower','upper','warm','random_points','seeds');
checkpoint();
fprintf('JOINT_SELECTED %s %s theta=(%.12g %.12g %.12g %.12g %.12g) correction=%.12g\n',scenario,policy,theta,best.Correction);
    function value=evaluate(candidate)
        d=template; d.model.params(pids)=candidate;
        accepted=false; info=NaN; correction=NaN; radius=NaN; distance=NaN; reciprocal=NaN; origin=false;
        try
            d=paper_solve(d); info=d.info(1);
            if info==0
                dr=d.solved.dr; model=d.model; n=model.endo_nbr;
                correction=.5*dr.ghs2(dr.inv_order_var(uid));
                G=dr.ghx(dr.inv_order_var,:); ids=dr.order_var(model.nstatic+(1:model.nspred));
                radius=max(abs(eig(G(ids,:)))); distance=min(abs(abs(dr.eigval)-1));
                jac=feval(model.fname+".dynamic_g1",repmat(d.ss,3,1),d.solved.exo_steady_state, ...
                    model.params,d.ss,model.dynamic_g1_sparse_rowval,model.dynamic_g1_sparse_colval,model.dynamic_g1_sparse_colptr);
                lead=full(jac(:,2*n+(1:n))); selector=zeros(model.nspred,n); selector(:,ids)=eye(model.nspred);
                reciprocal=rcond(full(jac(:,n+(1:n)))+lead+lead*G*selector);
                origin=all(paper_domain(d.ss+.5*dr.ghs2(dr.inv_order_var),d));
                accepted=isreal(correction) && isfinite(correction) && reciprocal>100*eps && radius<1 ...
                    && all(candidate>=lower) && all(candidate<=upper);
                reason="Accepted";
                if ~accepted, reason="Nonfinite correction, singular risk system, nonstationary state, or outside bounds"; end
            else
                reason="Dynare info "+info;
            end
        catch failure
            reason=string(failure.identifier)+": "+string(failure.message);
            save(fullfile(output,"exception_"+(size(rows,1)+1)+".mat"),'failure','candidate');
        end
        value=Inf; if accepted, value=1e4*(center-correction); end
        coefficients=zeros(5,1); coefficients(1:dimensions)=candidate;
        rows(end+1,:)=[{scenario,policy,size(rows,1)+1,phase,start_id},num2cell(coefficients'), ...
            {correction,accepted,reciprocal,radius,distance,origin,reason,info}];
        if mod(size(rows,1),250)==0
            fprintf('JOINT_EVAL %s %s %d %s correction=%.12g %s\n',scenario,policy,size(rows,1),phase,correction,reason);
            checkpoint();
        end
    end
    function value=unit_objective(z)
        value=evaluate(lower+scale.*z);
    end
    function e=records()
        e=cell2table(rows,VariableNames={'Scenario','Policy','Evaluation','Phase','Start','BondPi','BondY','RhoR','PhiPi','PhiY', ...
            'Correction','Accepted','RiskReciprocalCondition','StateRadius','RootDistance','OriginDomainPassed','Reason','DynareInfo'});
    end
    function t=start_table()
        t=cell2table(starts,VariableNames={'Scenario','Policy','Start','InitialBondPi','InitialBondY','InitialRhoR','InitialPhiPi','InitialPhiY', ...
            'FinalBondPi','FinalBondY','FinalRhoR','FinalPhiPi','FinalPhiY','ScaledObjective','ExitFlag','Iterations','FunctionCount','FirstOrderOptimality','Message','Dimensions'});
    end
    function check(label,error,tolerance)
        checks(end+1,:)={scenario,policy,label,error,tolerance,isreal(error) && isfinite(error) && error<=tolerance};
    end
    function checkpoint()
        paper_write(fullfile(output,'evaluations_progress.csv'),records());
        if ~isempty(starts), paper_write(fullfile(output,'starts_progress.csv'),start_table()); end
    end
end
