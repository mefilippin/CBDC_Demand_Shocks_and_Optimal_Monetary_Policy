function data = paper_solve(template)
% Re-evaluate a welfare policy with native second-order Dynare and saved shocks.
data = template;
data.options.order = 2;
data.options.k_order_solver = false;
data.options.pruning = true;
clear_persistent_variables(fileparts(which('dynare')),false);
[data.info,data.solved] = stoch_simul(data.model,data.options,template.solved,{'U'});
if data.info(1)==0
    assert(norm(data.solved.dr.ys-data.ss,Inf)<1e-12);
end
end
