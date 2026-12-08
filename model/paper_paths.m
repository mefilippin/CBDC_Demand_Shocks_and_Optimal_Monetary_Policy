function [summary,snapshots,evidence,domain,minima_table,checks]=paper_paths(d,m,E)
checks=cell(0,4);
        r=m.rule; [nq,N,T]=size(E); n=numel(d.ss);
        first=zeros(n,N,T); second=zeros(n,N,T); y1=zeros(n,N); y2=y1;
        bad=false(2*N,T); badutility=bad; quadratic=zeros(N,1);
        [~,labels]=paper_domain(d.ss,d); counts=zeros(numel(labels),1); minima=Inf(n,1);
        onset=struct('date',NaN(2*N,1),'levels',NaN(n,2*N),'conditions',false(numel(labels),2*N));
        snapshots=repmat(struct('Time',0,'Path',0,'Sign',1,'LagFirst',zeros(n,1),'LagSecond',zeros(n,1), ...
            'First',zeros(n,1),'Second',zeros(n,1),'Innovation',zeros(nq,1)),113,1);
        sample_count=0;
        for t=0:T-1
            lag1=y1; lag2=y2; innovation=reshape(E(:,:,t+1),nq,N);
            [y1,y2]=paper_step(r,lag1(r.ids,:),lag2(r.ids,:),innovation);
            first(:,:,t+1)=y1; second(:,:,t+1)=y2;
            levels=[d.ss+y1+y2,d.ss-y1+y2]; valid=paper_domain(levels,d);
            bad(:,t+1)=~all(valid,1)'; [~,utility_valid]=paper_utility(levels,m.preference);
            badutility(:,t+1)=~utility_valid'; counts=counts+sum(~valid,2); minima=min(minima,min(levels,[],2));
            newly=bad(:,t+1) & isnan(onset.date); onset.date(newly)=t;
            onset.levels(:,newly)=levels(:,newly); onset.conditions(:,newly)=~valid(:,newly);
            quadratic=quadratic+m.preference.beta^t*(m.gradient'*y2+0.5*sum(y1.*(m.hessian*y1),1))';
            paths=[]; signs=[1,-1];
            if t==0, paths=1; signs=1;
            elseif ismember(t,[1,4,20,100,250,500,799]), paths=1:8;
            end
            for path_id=paths
                for sign=signs
                    sample_count=sample_count+1;
                    snapshots(sample_count)=struct('Time',t,'Path',path_id,'Sign',sign,'LagFirst',sign*lag1(:,path_id), ...
                        'LagSecond',lag2(:,path_id),'First',sign*y1(:,path_id),'Second',y2(:,path_id),'Innovation',sign*innovation(:,path_id));
                end
            end
        end
        se=std(quadratic)/sqrt(N);
        record("probe_count",abs(sample_count-113),0);
        record("uncertainty_starts_next_date",norm(first(:,:,1),Inf),0);
        summary=table(2*N,T,nnz(bad),nnz(any(bad,2)),nnz(badutility),nnz(any(badutility,2)), ...
            mean(quadratic),m.finite,se,VariableNames={'Paths','Horizon','InvalidPeriodStates','InvalidPaths','UndefinedUtilityStates','UndefinedUtilityPaths','SampleQuadraticUtility','AnalyticFiniteUtility','MonteCarloSE'});
        evidence=struct('first',first,'second',second,'invalid',bad,'undefined_utility',badutility, ...
            'quadratic_utility',quadratic,'onset',onset,'domain_labels',labels,'domain_counts',counts,'minima',minima);
        domain=table(labels,counts,VariableNames={'Condition','InvalidPeriodStates'});
        minima_table=table(d.physical_names,minima,VariableNames={'Variable','MinimumSampleLevel'});
    checks=cell2table(checks,VariableNames={'Check','Error','Tolerance','Passed'});
    function record(label,error,tolerance)
        checks(end+1,:)={label,error,tolerance,isreal(error) && isfinite(error) && error<=tolerance};
    end
end
