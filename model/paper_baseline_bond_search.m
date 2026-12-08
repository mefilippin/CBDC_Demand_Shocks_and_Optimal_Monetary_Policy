function [tables,theta] = paper_baseline_bond_search(template,scenario,output)
% Original baseline search under non-interest-bearing CBDC (Table C.1).
start = [2;2;.5]; steps = [.2;.2;.2]; standard = [1.5;.2;.5];
options = cmaes('defaults',template.options.cmaes);
options.LBounds = [1.01;0;0]; options.UBounds = [4;4;.99];
logfile = fullfile(output,'evaluations.csv');
writelines("BondPi,BondY,RhoR,DynareInfo,ConditionalWelfare,Accepted",logfile);
standardLoss = paper_bond_objective(standard,template,logfile);
old = pwd; restoreFolder = onCleanup(@() cd(old));
cd(output); % CMA-ES writes its own progress files into the current folder.
seed = 1; rng(seed,'twister');
[~,~,evaluations,stopflag,history,best] = cmaes('paper_bond_objective',start,steps,options,template,logfile);
theta = best.x;
[loss,correction] = paper_bond_objective(theta,template,logfile);
tables.selection = table(scenario,"fixed_rate",theta(1),theta(2),theta(3),correction, ...
    VariableNames=["Scenario","Policy","BondPi","BondY","RhoR","Correction"]);
errors = [abs(loss-best.f);max([0;options.LBounds-theta;theta-options.UBounds]); ...
    max(0,loss-standardLoss);double(~any(ismember(string(stopflag),["tolfun","tolhistfun","tolx"])))];
tolerance = [1e-9;0;1e-9;0];
tables.search_checks = table(["selected_replay";"bounds";"dominates_standard";"convergence"], ...
    errors,tolerance,errors<=tolerance,VariableNames=["Check","Error","Tolerance","Passed"]);
save(fullfile(output,'search.mat'),'tables','theta','start','steps','options','seed','evaluations','stopflag','history','best');
end
