function [nodes,weights] = paper_nodes(order)
% Tensor Gauss-Hermite quadrature for the five active Gaussian innovations.
J=diag(sqrt(1:order-1),1)+diag(sqrt(1:order-1),-1);
[V,D]=eig(J); [x,indices]=sort(diag(D)); w=V(1,indices)'.^2;
N=order^5; nodes=zeros(7,N); weights=ones(N,1);
for j=1:5
    indices=1+mod(floor((0:N-1)/order^(j-1)),order);
    nodes(j+1,:)=x(indices)'; weights=weights.*w(indices);
end
assert(norm(nodes*weights,Inf)<1e-12);
assert(norm((nodes.*weights')*nodes'-diag([0,1,1,1,1,1,0]),Inf)<1e-12);
end
