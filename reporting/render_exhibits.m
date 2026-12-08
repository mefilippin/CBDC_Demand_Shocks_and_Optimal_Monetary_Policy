function render_exhibits(data,out)
write_calibration(data.calibration,out);
tableDir=fullfile(out,"tables"); mkdir(tableDir);
write_main_tables(data,tableDir);
sensitivity.write_tables(tableDir,data.impact,data.rankings);
sensitivity.write_psi_table(data.psi,fullfile(tableDir,"psi_impact.tex"));
names=["grid_impact","grid_welfare","psi_impact"];
ids=["E.6","E.7","E.8"];
for j=1:3
    movefile(fullfile(tableDir,names(j)+".tex"),fullfile(tableDir,"Table_"+ids(j)+".tex"));
end
impact=data.impact(:,["Bank","Lambda","Epsilon","DepositImpactPct","SpreadImpactBP"]);
impact.Epsilon="1/"+string(data.impact.Elasticity);
impact.DepositImpactPct=grid_values(impact.DepositImpactPct,3);
impact.SpreadImpactBP=grid_values(impact.SpreadImpactBP,2);
writetable(impact,fullfile(tableDir,"Table_E.6.csv"));
local=data.rankings.DiagnosticOnly;
gainCols=["NonInterestVsConstantPct","ResponsiveVsConstantPct"];
grid=data.rankings(:,["Bank","Lambda","Epsilon",gainCols,"NearPairs"]);
grid.Epsilon="1/"+string(data.rankings.Elasticity);
note=grid(local,["Bank","Lambda",gainCols]);
note{:,gainCols}=round(note{:,gainCols},6);
writetable(note,fullfile(tableDir,"Diagnostic_note_grid.csv"));
grid=grid(~local,:);
grid{:,gainCols}=grid_values(grid{:,gainCols},6);
writetable(grid,fullfile(tableDir,"Table_E.7.csv"));
psi=data.psi(:,["Bank","Psi","Regime","DepositsImpactPct","SpreadImpactBP"]);
psi.Psi=round(psi.Psi,2);
psi.DepositsImpactPct=round(psi.DepositsImpactPct,3);
psi.SpreadImpactBP=round(psi.SpreadImpactBP,2);
writetable(psi,fullfile(tableDir,"Table_E.8.csv"));
exercises=["fixed_bond","joint","fixed_bond","joint"];
links=["opt_mp","opt_mp_joint","tab:sens_epsilon_fixed","tab:sens_epsilon_joint"];
for j=1:4
    id="F."+j; t=data.decomposition(data.decomposition.Table==id,:);
    sensitivity.write_shock_table(tableDir,t,exercises(j),links(j),j>2);
    name="shock_decomposition_";
    if j>2, name=name+"epsilon_"; end
    movefile(fullfile(tableDir,name+exercises(j)+".tex"),fullfile(tableDir,"Table_"+id+".tex"));
    t=t(~endsWith(t.Scenario,"_eps_1_3"),["Scenario","Policy","Shock","CEPercent"]);
    printed=round(t.CEPercent,6);
    tinyTotal=j>2 & t.Shock=="All" & printed==0;
    printed(tinyTotal)=round(t.CEPercent(tinyTotal),3,'significant');
    t.CEPercent=printed;
    writetable(t,fullfile(tableDir,"Table_"+id+".csv"));
end
figDir=fullfile(out,"figures"); mkdir(figDir);
map=figure_map();
for j=1:height(map)
    render_figure(data.irfs,map(j,:),figDir);
end
end

function printed=grid_values(x,places)
% E.6 and E.7 show small nonzero values with two significant digits.
printed=round(x,places);
small=x~=0 & abs(x)<0.5*10^(-places);
printed(small)=round(x(small),2,'significant');
end
