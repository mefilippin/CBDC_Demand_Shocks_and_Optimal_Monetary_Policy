function result = paper_moments(data, horizon)
% Same discounted moment formulas; retain reconstruction failures for diagnostics.
model = data.model; dr = data.solved.dr; ss = data.ss;
id = @(name) find(data.physical_names==name);
par = @(name) model.params(strcmp(model.param_names,name));
n = model.endo_nbr;
r = struct('G',dr.ghx(dr.inv_order_var,:),'H',dr.ghu(dr.inv_order_var,:), ...
    'Kxx',dr.ghxx(dr.inv_order_var,:),'Kxu',dr.ghxu(dr.inv_order_var,:), ...
    'Kuu',dr.ghuu(dr.inv_order_var,:),'constant',0.5*dr.ghs2(dr.inv_order_var), ...
    'ids',dr.order_var(model.nstatic+(1:model.nspred)),'ss',ss);
assert(~ismember(id('U'),r.ids),'Welfare cannot enter allocation state recursion.');
p = struct('v',par('v'),'power',1-par('psii'),'xi',par('xii'), ...
    'iot',par('iot'),'beta',par('bet'),'ids',[id('c'),id('z'),id('l'),id('h')]);
assert(par('sig')==1);
g = zeros(n,1); H = zeros(n);
c=ss(p.ids(1)); z=ss(p.ids(2)); l=ss(p.ids(3)); h=ss(p.ids(4)); power=p.power;
A=(1-p.v)*c^power+p.v*z^power;
a=(1-p.v)*c^(power-1)/A; b=p.v*z^(power-1)/A;
f=log(A)/power-p.xi*l^(1+p.iot)/(1+p.iot); u0=h*f;
g(p.ids)=[h*a;h*b;-h*p.xi*l^p.iot;f];
H(p.ids(1),p.ids(1))=h*((power-1)*(1-p.v)*c^(power-2)/A-power*a^2);
H(p.ids(2),p.ids(2))=h*((power-1)*p.v*z^(power-2)/A-power*b^2);
H(p.ids(1),p.ids(2))=-h*power*a*b; H(p.ids(2),p.ids(1))=H(p.ids(1),p.ids(2));
H(p.ids(3),p.ids(3))=-h*p.xi*p.iot*l^(p.iot-1);
H(p.ids(1:3),p.ids(4))=[a;b;-p.xi*l^p.iot];
H(p.ids(4),p.ids(1:3))=H(p.ids(1:3),p.ids(4))';
ns=numel(r.ids); C=r.G(r.ids,:); Sigma=model.Sigma_e;
Q=r.H(r.ids,:)*Sigma*r.H(r.ids,:)'; beta=p.beta;
J=reshape((eye(ns^2)-beta*kron(C,C))\(beta/(1-beta)*Q(:)),ns,ns);
innovation=r.Kuu*Sigma(:);
means=(eye(ns)-beta*C)\(r.constant(r.ids)/(1-beta)+0.5*beta/(1-beta)*innovation(r.ids)+0.5*beta*r.Kxx(r.ids,:)*J(:));
ymeans=r.constant/(1-beta)+beta*r.G*means+0.5*beta*r.Kxx*J(:)+0.5*beta/(1-beta)*innovation;
ycov=beta*r.G*J*r.G'+beta/(1-beta)*r.H*Sigma*r.H';
total=g'*ymeans+0.5*sum(H.*ycov,'all');
expected=zeros(horizon,1); expected(1)=g'*r.constant;
m=r.constant(r.ids); P=zeros(ns);
for t=2:horizon
    my=r.G*m+r.constant+0.5*r.Kxx*P(:)+0.5*innovation;
    Vy=r.G*P*r.G'+r.H*Sigma*r.H';
    expected(t)=g'*my+0.5*sum(H.*Vy,'all');
    m=my(r.ids); P=Vy(r.ids,r.ids);
end
finite=(beta.^(0:horizon-1))*expected;
native=r.constant(id('U'));


result=struct('rule',r,'preference',p,'u0',u0,'gradient',g,'hessian',H, ...
    'mean',ymeans,'covariance',ycov,'mean_terms',g.*ymeans, ...
    'curvature_terms',0.5*H.*ycov,'correction',native,'reconstruction',total, ...
    'reconstruction_error',abs(total-native),'steady_reconstruction_error',abs(u0/(1-beta)-ss(id('U'))), ...
    'finite',finite,'state_radius',max(abs(eig(C))), ...
    'root_distance',min(abs(abs(dr.eigval)-1)));
end
