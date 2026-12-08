function write_tables(out,impact,welfare)
% Write both complete floats with the appendix's common bank/benefit/elasticity layout.
% Export the unranked local estimates separately in the E.7 diagnostic note.
low = welfare.Elasticity==3;
assert(isequal(welfare.DiagnosticOnly,low) && all(welfare.MaxPaths4Q(low)>=13), ...
    'Diagnostic results changed. Review the E.7 column heading and note.');
assert(all(contains(welfare.NearPairs,"C~R") == ...
    (contains(welfare.NearPairs,"C~N") & contains(welfare.NearPairs,"N~R"))), ...
    'Near-tie pairs changed. Review the E.7 star notation.');
for kind = ["impact","welfare"]
    if kind=="impact"
        data = impact;
        caption = "Deposit and deposit-spread responses to a CBDC-benefit shock under constant spread across benefit levels and substitution elasticities";
        columns = "Deposits & Spread";
        notes = "\textit{Note}: Entries give the first-quarter response to a $10\%$ increase in CBDC benefit. Deposits are in percent of their steady-state level and the deposit spread is in quarterly basis points. Over 40 quarters, each nonzero response reaches its largest absolute value on impact and retains its sign. The competitive-bank deposit spread is constant.";
    else
        data = welfare;
        caption = "Welfare gains with a fixed bond rule across benefit levels and substitution elasticities";
        columns = "\specialcell{Non-interest-\\bearing CBDC} & \specialcell{Responsive\\spread}";
        notes = "\textit{Note}: Entries give the welfare gains from non-interest-bearing CBDC and responsive spread relative to constant spread, in percent of steady-state consumption. At each calibration, we fix the bond rule at the coefficients selected under non-interest-bearing CBDC and optimize the responsive-spread rule with all five shocks active. We treat two policies as tied if their unrounded consumption-equivalent difference is below the threshold of $0.0001\%$ in absolute value. A * on responsive spread marks a tie with non-interest-bearing CBDC. A * on non-interest-bearing CBDC marks a tie with constant spread. Where both entries carry *, all three policies are pairwise tied. At $\bar{\epsilon}=1/3$, at least one policy produces four consecutive quarters of invalid allocations in at least 13 of 256 paths at each benefit level. The \hyperlink{note:grid_epsilon_welfare}{diagnostic note below} reports the local estimates for both banking structures.";
    end
    lines = [
        "\begin{table}[!htbp]"
        "\centering"
        "\caption{"+caption+"}"
        "\label{tab:grid_"+kind+"}"
        "\vskip 0.5em"
        "\small"
        "\setlength{\tabcolsep}{4pt}"
        "\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}lrrrrrr@{}}"
        "\toprule \toprule"
        " & \multicolumn{2}{c}{$\bar{\epsilon}=1/3$} & \multicolumn{2}{c}{$\bar{\epsilon}=1/6$} & \multicolumn{2}{c}{$\bar{\epsilon}=1/20$} \\"
        "\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(l){6-7}"
        "$\bar{\lambda}$ & "+join(repmat(columns,1,3)," & ")+" \\"
        "\midrule"
    ];
    body = strings(13,1); % Two panel headings, ten data rows, one panel break.
    line = 0;
    for bank = ["MBANK","CBANK"]
        if bank=="MBANK"
            panel = "Monopolistic banks";
        else
            line = line+1;
            body(line) = "\addlinespace";
            panel = "Competitive banks";
        end
        line = line+1;
        body(line) = "\multicolumn{7}{l}{"+panel+"} \\";
        for benefit = [.8,.9,1,1.1,1.2]
            entries = strings(1,7);
            entries(1) = compose("%.1f",benefit);
            column = 2;
            for elasticity = [3,6,20]
                row = data(data.Bank==bank & data.Lambda==benefit & data.Elasticity==elasticity,:);
                if kind=="impact"
                    entries(column) = tex_number(row.DepositImpactPct,3,"");
                    entries(column+1) = tex_number(row.SpreadImpactBP,2,"");
                elseif row.DiagnosticOnly
                    entries(column) = "\multicolumn{2}{c}{\hyperlink{note:grid_epsilon_welfare}{\textit{See diagnostic note}}}";
                else
                    flags = ["",""];
                    flags([contains(row.NearPairs,"C~N"),contains(row.NearPairs,"N~R")]) = "*";
                    entries(column) = tex_number(row.NonInterestVsConstantPct,6,flags(1));
                    entries(column+1) = tex_number(row.ResponsiveVsConstantPct,6,flags(2));
                end
                column = column+2;
            end
            line = line+1;
            body(line) = join(entries(entries~="")," & ")+" \\";
        end
    end
    writelines([lines; body; "\bottomrule"; "\end{tabular*}"; "\par\smallskip"; ...
        "\begin{minipage}{\linewidth}\footnotesize"; notes; "\end{minipage}"; "\end{table}"], ...
        fullfile(out,"grid_"+kind+".tex"));
end
write_grid_note(out,welfare(low,:));
end

function write_grid_note(out,local)
mono=sortrows(local(local.Bank=="MBANK",:),"Lambda");
comp=sortrows(local(local.Bank=="CBANK",:),"Lambda");
assert(isequal(mono.Lambda,comp.Lambda,[.8;.9;1;1.1;1.2]), 'Expected five common benefit levels.');
rows=[compose("%.1f",mono.Lambda),compose("$%.6f$",mono.NonInterestVsConstantPct), ...
    compose("$%.6f$",mono.ResponsiveVsConstantPct),compose("$%.6f$",comp.NonInterestVsConstantPct), ...
    compose("$%.6f$",comp.ResponsiveVsConstantPct)];
lines=[
    "\noindent\begin{minipage}{\linewidth}"
    "\hypertarget{note:grid_epsilon_welfare}{\textbf{Diagnostic note on the $\bar{\epsilon}=1/3$ grid comparisons.}}"
    "The entries below give the local second-order estimates for $\bar{\epsilon}=1/3$ in Table \ref{tab:grid_welfare}. Each entry is a consumption-equivalent difference in percent relative to constant spread."
    ""
    "\begin{center}"
    "\small"
    "\begin{tabular}{@{}lrrrr@{}}"
    "\toprule \toprule"
    " & \multicolumn{2}{c}{Monopolistic banks} & \multicolumn{2}{c}{Competitive banks} \\"
    "\cmidrule(lr){2-3}\cmidrule(l){4-5}"
    "$\bar{\lambda}$ & \specialcell{Non-interest-\\bearing CBDC} & \specialcell{Responsive\\spread} & \specialcell{Non-interest-\\bearing CBDC} & \specialcell{Responsive\\spread} \\"
    "\midrule"
    join(rows," & ",2)+" \\"
    "\bottomrule"
    "\end{tabular}"
    "\end{center}"
    "\end{minipage}"
];
writelines(lines,fullfile(out,"Diagnostic_note_grid.tex"));
end

function number = tex_number(value,places,flags)
% Retain the sign of effects smaller than the last printed decimal place.
if value~=0 && abs(value)<0.5*10^(-places)
    parts = split(string(sprintf('%.1e',value)),"e");
    number = parts(1)+"\!\times\!10^{"+str2double(parts(2))+"}";
    if flags~="", number = number+"{}"; end
else
    number = string(sprintf('%.*f',places,value));
end
if flags~="", number = number+"^{"+flags+"}"; end
number = "$"+number+"$";
end
