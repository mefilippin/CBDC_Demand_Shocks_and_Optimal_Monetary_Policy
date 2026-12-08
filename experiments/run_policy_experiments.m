function run_policy_experiments(work,inputFile,worker)
% Baseline, benefit sensitivity and inverse-substitutability sensitivity.
% Each bank/calibration is solved once per exercise, including overlapping rows.
baseArgs=matlab_expression(work)+",";
inputs=matlab_expression(inputFile);
for bank=["MBANK","CBANK"]
    for variant=["base","lowl","highl","eps_1_3","eps_1_20"]
        scenario=bank+"_"+variant;
        args=baseArgs+matlab_expression(scenario);
        worker("run_irfs("+args+","+inputs+");","irf_"+scenario);
        for exercise=["fixed_bond","joint"]
            worker("paper_welfare("+args+","+matlab_expression(exercise)+",'search',"+inputs+");",exercise+"_"+scenario);
        end
    end
end
end
