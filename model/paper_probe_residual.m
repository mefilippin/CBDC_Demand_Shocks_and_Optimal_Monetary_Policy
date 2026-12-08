function [evaluated,raw,present,invalid_mass,current]=paper_probe_residual(data,reference,r,snap,nodes,weights)
% Evaluate the original equations at one simulated state and all quadrature nodes.
model=reference.model; n=model.endo_nbr; N=numel(weights);
[f1,f2]=paper_step(r,repmat(snap.First(r.ids),1,N),repmat(snap.Second(r.ids),1,N),nodes);
lag=data.ss+snap.LagFirst+snap.LagSecond;
current=data.ss+snap.First+snap.Second;
future=data.ss+f1+f2;
present=all(paper_domain(lag,data)) && all(paper_domain(current,data));
future_valid=all(paper_domain(future,data),1); invalid_mass=double(~future_valid)*weights;
raw=NaN(n,1); evaluated=false;
if present && all(future_valid)
    values=zeros(n,N);
    for k=1:N
        values(:,k)=feval(model.fname+".dynamic_resid",[lag;current;future(:,k)],snap.Innovation,model.params,reference.ss);
    end
    evaluated=isreal(values) && all(isfinite(values),'all');
    if evaluated, raw=values*weights; end
end
end
