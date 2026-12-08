function write_calibration(fit,out)
assert(isequal(fit.targets.Target,["l";"kb_k";"r_n";"z_y";"g_y"]));
parameters=["xii";"eq";"phii";"v";"gs"];
[found,idx]=ismember(parameters,fit.parameters.Parameter); assert(all(found));
target=fit.targets.Requested;
assert(abs(3*target(1)-1)<1e-12);
targetValue=["1/3";compose("%.2f",target(2));compose("%.4f",target(3));compose("%.2f",target(4:5))];
fitted=fit.parameters.Recovered(idx);
value=[compose("%.2f",fitted(1:2));compose("%.6f",fitted(3));compose("%.4f",fitted(4));compose("%.2f",fitted(5))];
calibration=table(fit.targets.Target,targetValue,parameters,value,VariableNames=["Target","TargetValue","Parameter","FittedValue"]);
writetable(calibration,fullfile(out,"calibration.csv"));
shock=fit.costPush(:,["ImpliedSD","AppliedSD"]);
shock.ImpliedSD=round(shock.ImpliedSD,5);
writetable(shock,fullfile(out,"cost_push.csv"));
end
