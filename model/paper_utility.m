function [u,valid] = paper_utility(levels,p)
a=levels(p.ids,:); valid=all(a>0 & isfinite(a),1);
u=NaN(1,size(levels,2));
f=log((1-p.v)*a(1,valid).^p.power+p.v*a(2,valid).^p.power)/p.power-p.xi*a(3,valid).^(1+p.iot)/(1+p.iot);
u(valid)=a(4,valid).*f;
end
