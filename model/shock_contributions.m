function [corr,ce,savedCorr]=shock_contributions(folder,tables)
% Re-solve each policy with all shocks and with one shock at a time.
policies=["constant_spread","fixed_rate","logit_spread"];
corr = zeros(6,3);
savedCorr = zeros(1,3);
for p = 1:3
    corr(:,p) = solve_policy(fullfile(folder,policies(p)));
    idx = tables.welfare.Policy==policies(p);
    assert(nnz(idx)==1);
    savedCorr(p) = tables.welfare.Correction(idx);
end
ce = zeros(6,2);
for j = 1:6
    inputs = tables;
    for p = 1:3
        inputs.welfare.Correction(inputs.welfare.Policy==policies(p)) = corr(j,p);
    end
    units = welfare_units(inputs);
    for p = 2:3
        idx = units.Policy==policies(p) & units.ReferencePolicy=="constant_spread";
        assert(nnz(idx)==1 && units.ConsumptionEquivalentExists(idx));
        ce(j,p-1) = units.ConsumptionEquivalentPercent(idx);
    end
end
end

function corr = solve_policy(directory)
modelDirectory = fullfile(directory,'model');
addpath(modelDirectory);
cleanup = onCleanup(@() rmpath(modelDirectory));
source = load(fullfile(directory,'solution.mat'),'data');
template = source.data;
assert(startsWith(which(template.model.fname+".static_resid"),modelDirectory+filesep,'IgnoreCase',true));
names = string(template.model.param_names);
[found,scaleIds] = ismember(["el_std","ee_std","ea_std","eet_std","eg_std"],names);
assert(all(found) && all(template.model.params(scaleIds)>0));
assert(all(template.model.params(ismember(names,["eh_std","eR_std"]))==0));
assert(isequal(template.model.Sigma_e,eye(size(template.model.Sigma_e))));
corr = zeros(6,1);
for j = 1:6
    input = template;
    if j>1
        input.model.params(scaleIds) = 0;
        input.model.params(scaleIds(j-1)) = template.model.params(scaleIds(j-1));
    end
    sol = paper_solve(input);
    assert(sol.info(1)==0,'Failed to solve %s, shock index %d',directory,j);
    dr = sol.solved.dr;
    corr(j) = 0.5*dr.ghs2(dr.inv_order_var(sol.physical_names=="U"));
end
end
