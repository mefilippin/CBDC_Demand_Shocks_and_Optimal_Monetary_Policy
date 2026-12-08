function [tables,theta] = paper_spread_search(template, scenario, output, warm)
% Search [0,600] inflation / [0,50] output with retained in-box prior starts.
pnames=string(template.model.param_names);
pids=[find(pnames=="thpx");find(pnames=="thyx")];
par=@(name) template.model.params(pnames==name);
rho=par("rhX"); xbar=par("xms"); benchmark=(1-par("rhR"))*par("thp");
assert(rho==0.5); scale=benchmark/((1-rho)*xbar); bound=[600;50]; multiplier=bound/scale;
axis=[0,.01,.025,.05,.1,.25,.5,.75,1]; uid=find(template.physical_names=="U");
rows=cell(0,16); starts=cell(0,15); checks=cell(0,5);
phase="reference"; start_id=0; fixed_id=0; fixed_value=NaN; center=0;
evaluate_raw([0;0]); assert(rows{end,8}); center=rows{end,10};
phase="prior"; prior_values=zeros(height(warm),1);
for j=1:height(warm)
    evaluate_raw([warm.PhiPi(j);warm.PhiY(j)]); assert(rows{end,8}); prior_values(j)=rows{end,10};
    check(warm.Source(j)+"_replay_"+warm.Policy(j),abs(prior_values(j)-warm.Correction(j)),1e-10);
end
settings=optimoptions('fmincon','Algorithm','sqp','Display','off','FiniteDifferenceType','central', ...
    'FiniteDifferenceStepSize',1e-5,'TypicalX',[1;1],'OptimalityTolerance',1e-8, ...
    'StepTolerance',1e-8,'ConstraintTolerance',1e-10,'MaxIterations',150,'MaxFunctionEvaluations',1500);
phase="grid";
for a=axis, for b=axis, evaluate_raw(bound.*[a;b]); end, end
grid=records(); grid=sortrows(grid(grid.Phase=="grid" & grid.Accepted,:),'Correction','descend');
corners=grid(ismember(grid.PhiPi,[0,bound(1)]) & ismember(grid.PhiY,[0,bound(2)]),:);
seeds=unique([[grid.PhiPi(1:min(3,height(grid))),grid.PhiY(1:min(3,height(grid)))]; ...
    [corners.PhiPi,corners.PhiY];[warm.PhiPi,warm.PhiY];[.5,.5].*bound']./bound','rows','stable');
phase="box"; refine(seeds);
phase="edge";
for fixed_id=1:2
    for fixed_value=[0,1]
        line=grid;
        if fixed_id==1, line=line(line.PhiPi==bound(1)*fixed_value,:); else, line=line(line.PhiY==bound(2)*fixed_value,:); end
        refine([line.PhiPi(1:min(2,height(line))),line.PhiY(1:min(2,height(line)))]./bound');
    end
end
e=records(); eligible=e.Accepted & e.PhiPi>=0 & e.PhiPi<=bound(1) & e.PhiY>=0 & e.PhiY<=bound(2);
valid=e(eligible,:); [~,j]=max(valid.Correction); best=valid(j,:); theta=[best.PhiPi;best.PhiY];
phase="replay"; start_id=0; fixed_id=0; fixed_value=NaN; evaluate_raw(theta);
check("selected_replay",abs(rows{end,10}-best.Correction),1e-10);
check("bounds",max([0;-theta;theta-bound]),0);
check("dominates_grid",max(0,max(grid.Correction)-best.Correction),1e-10);
check("dominates_prior_selections",max(0,max(prior_values)-best.Correction),1e-10);
check("dominates_constant_spread",max(0,center-best.Correction),1e-10);
tables=struct('evaluations',records(),'optimizer_starts',start_table(),'warm_seeds',warm);
tables.selection=table(scenario,multiplier(1),multiplier(2),benchmark,bound(1),bound(2),theta(1),theta(2),rho, ...
    (1-rho)*(1-xbar)*theta(1),(1-rho)*(1-xbar)*theta(2), ...
    (1-rho)*xbar*theta(1),(1-rho)*xbar*theta(2),theta(1)/scale,theta(2)/scale, ...
    best.Correction,theta(1)>=bound(1)*(1-1e-6),theta(2)>=bound(2)*(1-1e-6), ...
    theta(1)<=bound(1)*1e-6,theta(2)<=bound(2)*1e-6,best.OriginDomainPassed, ...
    VariableNames={'Scenario','MultiplierPi','MultiplierY','FixedRateImpact','BoundPi','BoundY','PhiPi','PhiY','RhoX', ...
    'ImpactElasticityPi','ImpactElasticityY','RateDifferenceImpactPi','RateDifferenceImpactY', ...
    'BenchmarkFractionPi','BenchmarkFractionY','Correction','UpperPi','UpperY','LowerPi','LowerY','OriginDomainPassed'});
tables.search_checks=cell2table(checks,VariableNames={'Scenario','Check','Error','Tolerance','Passed'});
save(fullfile(output,'search.mat'),'tables','theta','settings','axis','bound','multiplier','warm','benchmark'); checkpoint();
fprintf('RECTANGLE_SELECTED %s phi=(%.12g,%.12g) bounds=(%.12g,%.12g) correction=%.12g\n',scenario,theta,bound,best.Correction);

    function value=evaluate_raw(candidate)
        d=template; d.model.params(pids)=candidate;
        accepted=false; info=NaN; correction=NaN; radius=NaN; distance=NaN; reciprocal=NaN; origin=false;
        try
            d=paper_solve(d); info=d.info(1);
            if info==0
                dr=d.solved.dr; model=d.model; n=model.endo_nbr;
                correction=0.5*dr.ghs2(dr.inv_order_var(uid));
                G=dr.ghx(dr.inv_order_var,:); ids=dr.order_var(model.nstatic+(1:model.nspred));
                radius=max(abs(eig(G(ids,:)))); distance=min(abs(abs(dr.eigval)-1));
                jac=feval(model.fname+".dynamic_g1",repmat(d.ss,3,1),d.solved.exo_steady_state, ...
                    model.params,d.ss,model.dynamic_g1_sparse_rowval,model.dynamic_g1_sparse_colval,model.dynamic_g1_sparse_colptr);
                lead=full(jac(:,2*n+(1:n))); selector=zeros(model.nspred,n); selector(:,ids)=eye(model.nspred);
                reciprocal=rcond(full(jac(:,n+(1:n)))+lead+lead*G*selector);
                origin=all(paper_domain(d.ss+0.5*dr.ghs2(dr.inv_order_var),d));
                accepted=isreal(correction) && isfinite(correction) && reciprocal>100*eps && radius<1;
                reason="Accepted";
                if ~accepted, reason="Nonfinite correction, singular risk system, or nonstationary state"; end
            else
                reason="Dynare info "+info;
            end
        catch failure
            reason=string(failure.identifier)+": "+string(failure.message);
            save(fullfile(output,"exception_"+(size(rows,1)+1)+".mat"),'failure','candidate');
        end
        value=Inf; if accepted, value=1e4*(center-correction); end
        rows(end+1,:)={scenario,size(rows,1)+1,phase,start_id,fixed_id,fixed_coefficient(),candidate(1), ...
            accepted,candidate(2),correction,reciprocal,radius,distance,origin,reason,info};
        if mod(size(rows,1),100)==0
            fprintf('RECTANGLE_EVAL %s %d %s phi=(%.7g,%.7g) %s\n',scenario,size(rows,1),phase,candidate,reason);
            checkpoint();
        end
    end
    function value=reduced(z)
        if fixed_id==0, unit=z;
        else, unit=zeros(2,1); unit(fixed_id)=fixed_value; unit(3-fixed_id)=z; end
        value=evaluate_raw(bound.*unit);
    end
    function refine(seeds)
        for k=1:size(seeds,1)
            start_id=k; initial=seeds(k,:)'; opts=settings;
            if fixed_id==0, x=initial; else, x=initial(3-fixed_id); opts.TypicalX=1; end
            final=NaN(2,1); fval=NaN; flag=NaN; iterations=NaN; calls=NaN; optimality=NaN;
            try
                [z,fval,flag,details]=fmincon(@reduced,x,[],[],[],[],zeros(size(x)),ones(size(x)),[],opts);
                final=initial; if fixed_id==0, final=z; else, final(3-fixed_id)=z; end
                iterations=details.iterations; calls=details.funcCount; optimality=details.firstorderopt; message=string(details.message);
            catch failure
                message=string(failure.identifier)+": "+string(failure.message);
                save(fullfile(output,"start_failure_"+(size(starts,1)+1)+".mat"),'failure','initial','phase','fixed_id','fixed_value');
            end
            starts(end+1,:)={scenario,phase,fixed_id,fixed_coefficient(),k,bound(1)*initial(1),bound(2)*initial(2), ...
                bound(1)*final(1),bound(2)*final(2),fval,flag,iterations,calls,optimality,message}; %#ok<AGROW>
            checkpoint();
        end
    end
    function value=fixed_coefficient()
        value=NaN;
        if fixed_id>0, value=bound(fixed_id)*fixed_value; end
    end
    function e=records()
        e=cell2table(rows,VariableNames={'Scenario','Evaluation','Phase','Start','FixedId','FixedValue', ...
            'PhiPi','Accepted','PhiY','Correction','RiskReciprocalCondition','StateRadius','RootDistance','OriginDomainPassed','Reason','DynareInfo'});
    end
    function t=start_table()
        t=cell2table(starts,VariableNames={'Scenario','Phase','FixedId','FixedValue','Start','InitialPhiPi', ...
            'InitialPhiY','FinalPhiPi','FinalPhiY','ScaledObjective','ExitFlag','Iterations','FunctionCount','FirstOrderOptimality','Message'});
    end
    function check(label,error,tolerance)
        checks(end+1,:)={scenario,label,error,tolerance,error<=tolerance};
        assert(error<=tolerance,'Rectangular search consistency failure: %s',label);
    end
    function checkpoint()
        paper_write(fullfile(output,'evaluations_progress.csv'),records());
        if ~isempty(starts), paper_write(fullfile(output,'starts_progress.csv'),start_table()); end
    end
end
