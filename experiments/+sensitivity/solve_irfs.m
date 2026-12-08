function solve_irfs(out,inputFile,mainIRFs,epsilonIRFs)
% Positive CBDC-benefit shock, constant spread. Impact is quarter 1.
setup_paper_dynare;
for bank=["MBANK","CBANK"]
    base=baseline_settings(bank+"_base","irf",inputFile);
    for elasticity=[3,6,20]
        if elasticity==6
            anchorBatch=mainIRFs; anchorCase=bank+"_base";
        else
            anchorBatch=epsilonIRFs; anchorCase=bank+"_eps_1_"+elasticity;
        end
        anchor=load(fullfile(anchorBatch,'runs',"irf_"+anchorCase,'constant_spread','solution.mat'),'data');
        anchorSS=anchor.data.ss;
        % Work outwards from lambda=1, using accepted or neighboring solutions as guesses only.
        for lambda=[1,.9,.8,1.1,1.2]
            guess=anchorSS;
            if lambda==.8 || lambda==1.2
                neighbor=bank+"_L"+round(10*(1+sign(lambda-1)*.1))+"_E"+elasticity;
                seedFile=fullfile(out,neighbor,'completed.mat');
                seed=load(seedFile,'steady'); guess=seed.steady;
            end
            sensitivity.solve_irf_cell(out,base,bank,lambda,elasticity,guess);
        end
    end
end
end
