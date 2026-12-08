function [impact,paths,rankings]=run_grid(work,inputFile,worker)
% Appendix E.6 and E.7. Reuse the ten welfare cells already solved.
grid=fullfile(work,"grid"); mkdir(grid);
args=matlab_expression(grid); inputs=matlab_expression(inputFile); anchor=matlab_expression(work);
worker("sensitivity.solve_irfs("+args+","+inputs+","+anchor+","+anchor+");","grid_irfs");
effects=cell(30,6); diagnostics=cell(60,3); welfare=cell(30,10); i=0;
for bank=["MBANK","CBANK"]
    for lambda=[.8,.9,1,1.1,1.2]
        for elasticity=[3,6,20]
            i=i+1;
            scenario=bank+"_L"+round(10*lambda)+"_E"+elasticity;
            s=load(fullfile(grid,scenario,"completed.mat"));
            spread=s.spread;
            if bank=="CBANK", spread(:)=0; end
            effects(i,:)={bank,lambda,1/elasticity,elasticity,s.deposits(1),spread(1)};
            for k=1:2
                x=s.deposits; if k==2, x=spread; end
                nz=x(abs(x)>1e-12*max(abs(x))); [~,peak]=max(abs(x));
                diagnostics(2*i-2+k,:)={x(1),peak,nnz(diff(sign(nz)))};
            end
            if elasticity==6 && ismember(lambda,[.9,1,1.1])
                variants=["lowl","base","highl"];
                scenario=bank+"_"+variants(lambda==[.9,1,1.1]); batch=work;
            elseif lambda==1
                scenario=bank+"_eps_1_"+elasticity; batch=work;
            else
                batch=grid;
                call="sensitivity.solve_welfare_cell("+args+","+matlab_expression(bank)+","+lambda+","+elasticity+","+inputs+");";
                worker(call,"grid_"+scenario);
            end
            folder=fullfile(batch,"runs","fixed_bond_"+scenario);
            solved=load(fullfile(folder,"results.mat"),"tables"); t=solved.tables;
            assert(all(t.checks.Passed)); u=welfare_units(t); assert(all(u.ConsumptionEquivalentExists));
            ce=@(p,r) u.ConsumptionEquivalentPercent(u.Policy==p & u.ReferencePolicy==r);
            gaps=[ce("fixed_rate","constant_spread"),ce("logit_spread","constant_spread"),ce("logit_spread","fixed_rate")];
            pairs=["C~N","C~R","N~R"]; near=join(pairs(abs(gaps)<=.0001),";");
            maxPaths=0; coverage=true(113,1);
            for policy=["constant_spread","fixed_rate","logit_spread"]
                mask=logical(h5read(fullfile(folder,policy,"evidence.mat"),"/evidence/invalid"));
                four=mask(:,1:end-3)&mask(:,2:end-2)&mask(:,3:end-1)&mask(:,4:end);
                maxPaths=max(maxPaths,nnz(any(four,2)));
                probes=sortrows(t.probes(t.probes.Policy==policy & t.probes.QuadratureOrder==3,:),"Sample");
                assert(isequal(probes.Sample,(1:113)')); coverage=coverage & probes.Evaluated;
            end
            diagnostic=maxPaths>=13 || nnz(coverage)<.9*113 || any(~t.allocations.DomainPassed);
            welfare(i,:)={bank,lambda,1/elasticity,elasticity,gaps(1),gaps(2),gaps(3),near,diagnostic,maxPaths};
        end
    end
end
impact=cell2table(effects,VariableNames=["Bank","Lambda","Epsilon","Elasticity","DepositImpactPct","SpreadImpactBP"]);
paths=cell2table(diagnostics,VariableNames=["Impact","PeakQuarter","ReversalCount"]);
rankings=cell2table(welfare,VariableNames=["Bank","Lambda","Epsilon","Elasticity","NonInterestVsConstantPct", ...
    "ResponsiveVsConstantPct","ResponsiveVsNonInterestPct","NearPairs","DiagnosticOnly","MaxPaths4Q"]);
end
