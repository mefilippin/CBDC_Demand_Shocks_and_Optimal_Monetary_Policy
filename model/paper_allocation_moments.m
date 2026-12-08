function result = paper_allocation_moments(data, moments, horizon)
% Conditional moments in the canonical physical level coordinates.
r=moments.rule; n=numel(data.ss); ns=numel(r.ids); beta=moments.preference.beta;
Sigma=data.model.Sigma_e; innovation=r.Kuu*Sigma(:);
means=zeros(n,horizon); variances=zeros(n,horizon); costs=zeros(3,horizon); utility=zeros(1,horizon);
m=zeros(ns,1); P=zeros(ns);
for t=1:horizon
    if t==1
        native=r.constant; V=zeros(n);
    else
        native=r.G*m+r.constant+0.5*r.Kxx*P(:)+0.5*innovation;
        V=r.G*P*r.G'+r.H*Sigma*r.H';
    end
    physical=native;
    covariance=V;
    means(:,t)=physical; variances(:,t)=diag(covariance);
    costs(:,t)=resource_corrections(physical,covariance);
    utility(t)=moments.gradient'*physical+0.5*sum(moments.hessian.*covariance,'all');
    m=native(r.ids); P=V(r.ids,r.ids);
end
discounted_mean=moments.mean;
discounted_covariance=moments.covariance;
result=struct('mean',means,'variance',variances,'discounted_mean',discounted_mean, ...
    'discounted_covariance',discounted_covariance,'costs',costs, ...
    'discounted_costs',resource_corrections(discounted_mean,discounted_covariance), ...
    'cost_names',["CBDC_resource_cost","Deposit_operating_cost","Reserve_resource_cost"], ...
    'dates',0:horizon-1,'beta',beta,'utility',utility);

    function values=resource_corrections(mu,C)
        id=@(name) find(data.physical_names==name);
        par=@(name) data.model.params(strcmp(data.model.param_names,name));
        m_id=id('m'); n_id=id('n'); o_id=id('ome'); z_id=id('zet');
        ss=data.ss;
        values=[par('mum')*mu(m_id); ...
            ss(n_id)*mu(o_id)+ss(o_id)*mu(n_id)+C(n_id,o_id); ...
            par('mur')*(ss(n_id)*mu(z_id)+ss(z_id)*mu(n_id)+C(n_id,z_id))];
    end
end
