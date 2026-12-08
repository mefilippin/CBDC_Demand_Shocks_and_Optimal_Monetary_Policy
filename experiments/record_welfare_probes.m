function record_welfare_probes(data,moments,snapshots,policy,append,~)
% Tables D.1, E.4, E.5 and the grid diagnostic use order-three probe coverage.
sample=(1:numel(snapshots))';
evaluated=false(size(sample));
[nodes,weights]=paper_nodes(3);
for j=1:numel(sample)
    evaluated(j)=paper_probe_residual(data,data,moments.rule,snapshots(j),nodes,weights);
end
probes=table(sample,repmat(3,size(sample)),evaluated,VariableNames=["Sample","QuadratureOrder","Evaluated"]);
append('probes',probes,policy);
end
