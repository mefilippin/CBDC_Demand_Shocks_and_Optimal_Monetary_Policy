function [loss,correction] = paper_bond_objective(theta,template,logfile)
% Dynare CMA-ES calls this objective by name. Retain every evaluation.
names = string(template.model.param_names);
parameters = ["thp","thy","rhR"];
for j = 1:3
    template.model.params(names==parameters(j)) = theta(j);
end
data = paper_solve(template);
correction = NaN; welfare = NaN;
if data.info(1)==0
    uid = find(data.physical_names=="U");
    dr = data.solved.dr;
    correction = 0.5*dr.ghs2(dr.inv_order_var(uid));
    welfare = dr.ys(uid)+correction;
end
accepted = data.info(1)==0 && isreal(welfare) && isfinite(welfare);
loss = 1e5+sum(theta.^2);
if accepted, loss = -welfare; end
fid = fopen(logfile,'a'); assert(fid~=-1);
closeFile = onCleanup(@() fclose(fid));
fprintf(fid,'%.17g,%.17g,%.17g,%d,%.17g,%d\n',theta,data.info(1),real(welfare),accepted);
end
