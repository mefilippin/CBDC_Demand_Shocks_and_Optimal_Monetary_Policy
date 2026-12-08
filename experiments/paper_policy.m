function config=paper_policy(config, regime, coefficients)
% Apply one canonical five-coefficient vector; CBDC smoothing remains 0.5.
config.regime=regime;
names=["thp","thy","rhR","thpx","thyx"];
for j=1:5, config.parameters(config.parameter_names==names(j))=coefficients(j); end
config.parameters(config.parameter_names=="rhX")=.5;
end
