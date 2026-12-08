function write_psi_table(impact,file)
lines = [
    "\begin{table}[!htbp]"
    "\centering"
    "\caption{Deposit and deposit-spread responses to a CBDC-benefit shock at alternative values of $\psi$}"
    "\label{tab:psi_impact}"
    "\vskip 0.5em"
    "\small"
    "\setlength{\tabcolsep}{4pt}"
    "\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrr@{}}"
    "\toprule \toprule"
    " & \multicolumn{2}{c}{Constant spread} & \multicolumn{2}{c}{\specialcell{Non-interest-\\bearing CBDC}} & \multicolumn{2}{c}{Responsive spread} \\"
    "\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(l){6-7}"
    "$\psi$ & Deposits & Spread & Deposits & Spread & Deposits & Spread \\"
    "\midrule"
];
for bank = ["MBANK","CBANK"]
    panel = sortrows(impact(impact.Bank==bank,:),'Psi');
    if bank=="MBANK"
        heading = "\multicolumn{7}{l}{Monopolistic banks} \\";
    else
        heading = ["\addlinespace"; "\multicolumn{7}{l}{Competitive banks} \\"];
    end
    base = panel(panel.Regime=="constant_spread",:);
    rows = strings(height(base),7);
    rows(:,1) = string(base.Psi);
    rows(base.Baseline,1) = compose("%.2f (baseline)",base.Psi(base.Baseline));
    column = 2;
    for policy = ["constant_spread","fixed_rate","logit_spread"]
        values = panel(panel.Regime==policy,:);
        rows(:,column) = compose("$%.3f$",values.DepositsImpactPct);
        rows(:,column+1) = compose("$%.2f$",values.SpreadImpactBP);
        column = column+2;
    end
    rows = replace(rows,["$-0.000$","$-0.00$"],["$0.000$","$0.00$"]);
    lines = [lines; heading; join(rows," & ",2)+" \\"]; %#ok<AGROW>
end
writelines([lines
    "\bottomrule"
    "\end{tabular*}"
    "\par\smallskip"
    "\begin{minipage}{\linewidth}\footnotesize"
    "\textit{Note}: Entries give first-quarter responses to a $10\%$ increase in CBDC benefit. Deposits are in percent of their steady-state level and the deposit spread is in quarterly basis points. The elasticity of substitution between consumption and liquidity is $1/\psi$. We hold the liquidity weight $v$ fixed and solve for the steady state at each $\psi$."
    "\end{minipage}"
    "\end{table}"],file);
end
