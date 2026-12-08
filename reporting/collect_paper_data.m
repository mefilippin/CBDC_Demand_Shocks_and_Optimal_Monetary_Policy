function data=collect_paper_data(work)
% Read only this run's solutions. Each baseline also appears in Appendix E.
runs=fullfile(work,"runs");
map=figure_map(); curves=cell(height(map),1);
for j=1:height(map)
    s=load(fullfile(runs,"irf_"+map.scenario(j),"results.mat"),"tables");
    curves{j}=s.tables.irfs(s.tables.irfs.Shock==map.shock(j),:);
end
data.irfs=vertcat(curves{:});
data.decomposition=table(); data.jointGain=table();
policies=["constant_spread","fixed_rate","logit_spread"];
shocks=["All";"CBDC benefit";"Inverse substitutability";"Productivity";"Cost-push";"Government spending"];
for bank=["MBANK","CBANK"]
    for variant=["base","lowl","highl","eps_1_3","eps_1_20"]
        scenario=bank+"_"+variant;
        groups="main";
        if startsWith(variant,"eps"), groups="epsilon"; elseif variant=="base", groups=["main","epsilon"]; end
        for exercise=["fixed_bond","joint"]
            folder=fullfile(runs,exercise+"_"+scenario);
            s=load(fullfile(folder,"results.mat"),"tables"); t=s.tables;
            assert(all(t.checks.Passed));
            row=struct('welfare',t.welfare,'selection',t.selection,'parameters',t.parameters,'allocations',t.allocations);
            for policy=policies
                row.invalid.(policy)=logical(h5read(fullfile(folder,policy,"evidence.mat"),"/evidence/invalid"));
                probes=sortrows(t.probes(t.probes.Policy==policy & t.probes.QuadratureOrder==3,:),"Sample");
                assert(isequal(probes.Sample,(1:113)') && isequal(size(row.invalid.(policy)),[256,800]));
                row.probes.(policy)=probes.Evaluated;
            end
            [corr,ce,savedCorr]=shock_contributions(folder,t);
            assert(max(abs(corr(1,:)-savedCorr))<1e-10 && max(abs(sum(corr(2:end,:),1)-corr(1,:)))<1e-10);
            units=welfare_units(t);
            for group=groups
                data.(group).(exercise).(scenario)=row;
                id="F."+(1+2*(group=="epsilon")+(exercise=="joint"));
                for k=2:3
                    delta=corr(:,k)-corr(:,1);
                    u=units(units.Policy==policies(k) & units.ReferencePolicy=="constant_spread",:);
                    assert(u.ConsumptionEquivalentExists && abs(ce(1,k-1)-u.ConsumptionEquivalentPercent)<1e-10);
                    part=table(repmat(id,6,1),repmat(scenario,6,1),repmat(policies(k),6,1),shocks,delta,ce(:,k-1), ...
                        VariableNames=["Table","Scenario","Policy","Shock","WelfareDifference","CEPercent"]);
                    data.decomposition=[data.decomposition;part];
                end
            end
            if exercise=="joint" && any(groups=="main")
                % Incremental welfare from joint optimization, relative to the
                % same responsive-spread policy class in the fixed-bond exercise.
                u=units(units.Policy=="logit_spread" & units.ReferencePolicy=="fixed_rate",:);
                fixed=data.main.fixed_bond.(scenario).welfare;
                delta=u.Correction-fixed.Correction(fixed.Policy==u.Policy);
                q=1-u.Psi;
                gain=100*expm1(log1p(expm1(q*(1-u.Beta)/u.Hs*delta)/u.ConsumptionWeight)/q);
                data.jointGain=[data.jointGain;table(scenario,u.Policy,gain,VariableNames=["Scenario","Policy","ConsumptionEquivalentPercent"])];
            end
        end
    end
end
end
