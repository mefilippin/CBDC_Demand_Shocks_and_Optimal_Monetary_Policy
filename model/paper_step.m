function [first,second] = paper_step(rule, x1, x2, innovations)
% Pruned simulation of native tensors; checked against Dynare simult_.
first=rule.G*x1+rule.H*innovations;
second=rule.G*x2+rule.constant+0.5*rule.Kxx*column_kron(x1,x1)+ ...
    rule.Kxu*column_kron(x1,innovations)+0.5*rule.Kuu*column_kron(innovations,innovations);
end

function product=column_kron(a,b)
N=size(a,2);
product=reshape(reshape(b,size(b,1),1,N).*reshape(a,1,size(a,1),N),size(a,1)*size(b,1),N);
end
