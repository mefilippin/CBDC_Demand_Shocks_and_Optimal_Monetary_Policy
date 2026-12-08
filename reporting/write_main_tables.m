function write_main_tables(data,out)
% Build tables 1–4, C.1, D.1 and E.1–E.5 from calibration, solutions and masks.
p = data.main.fixed_bond.MBANK_base.parameters;
codes = ["bet","sig","psii","iot","v","xii","lams","epss","phii","vphi","eq", ...
    "alp","del","the","etas","thc","as","mur","mum","pis","Rrs","Rms","xms"]';
[found,idx] = ismember(codes,p.Parameter(p.Policy=="fixed_rate")); assert(all(found));
values = p.Value(p.Policy=="fixed_rate");
write_rows("1",codes,values(idx),"Value");
for group = ["main","epsilon"]
    variants = ["base","lowl","highl"];
    if group=="epsilon", variants = ["base","eps_1_3","eps_1_20"]; end
    for exercise = ["fixed_bond","joint"]
        ids = strings(6,1); gains = zeros(6,2); spread = gains; bond = zeros(6,3);
        diagIds = strings(18,1); counts = zeros(18,6);
        i=0; k=0;
        for bank = ["MBANK","CBANK"]
            for variant = variants
                i=i+1; scenario=bank+"_"+variant; ids(i)=scenario;
                t = data.(group).(exercise).(scenario);
                units = welfare_units(t);
                policies = ["constant_spread","fixed_rate","logit_spread"];
                for j=1:3
                    policy=policies(j);
                    if j>1
                        ix=units.Policy==policy & units.ReferencePolicy=="constant_spread";
                        assert(nnz(ix)==1 && units.ConsumptionEquivalentExists(ix));
                        gains(i,j-1)=units.ConsumptionEquivalentPercent(ix);
                    end
                    mask=t.invalid.(policy);
                    probes=t.probes.(policy);
                    if group=="main" && exercise=="joint"
                        fixed=data.main.fixed_bond.(scenario);
                        assert(isequal(mask,fixed.invalid.(policy)) && isequal(probes,fixed.probes.(policy)));
                    end
                    k=k+1; diagIds(k)=scenario+"/"+policy;
                    two=mask(:,1:end-1) & mask(:,2:end);
                    four=two(:,1:end-2) & two(:,3:end);
                    counts(k,:)=[nnz(any(mask,2)),nnz(any(two,2)),nnz(any(four,2)), ...
                        nnz(mask),100*nnz(mask)/numel(mask),nnz(probes)];
                end
                sel=t.selection(t.selection.Policy=="logit_spread",:);
                x=t.parameters.Value(t.parameters.Parameter=="xms" & t.parameters.Policy=="logit_spread");
                spread(i,:)=x*[sel.PhiPi,sel.PhiY];
                bond(i,:)=t.selection{t.selection.Policy=="fixed_rate",{'BondPi','BondY','RhoR'}};
            end
        end
        diagCols=["PathsAny","Paths2Q","Paths4Q","InvalidQuarters","InvalidPercent","EvaluableProbes"];
        gainCols=["NonInterestBearingCEPercent","ResponsiveCEPercent"];
        spreadCols=["InflationResponse","OutputResponse"];
        if group=="main"
            if exercise=="fixed_bond"
                write_rows("2",ids,gains,gainCols);
                write_rows("3",ids,spread,spreadCols);
                write_rows("C.1",ids,bond,["InflationResponse","OutputResponse","Inertia"]);
                write_rows("D.1",diagIds,counts,diagCols);
            else
                write_rows("4",ids,gains,gainCols);
            end
        else
            show=~endsWith(ids,"_eps_1_3");
            if exercise=="fixed_bond"
                write_rows("E.1",ids(show),gains(show,:),gainCols);
                write_rows("E.2",ids,spread,spreadCols);
                write_rows("E.4",diagIds,counts,diagCols);
            else
                write_rows("E.3",ids(show),gains(show,:),gainCols);
                write_rows("E.5",diagIds,counts,diagCols);
            end
            local=gains(~show,:).';
            epsilonNote.(exercise)=local(:);
        end
    end
end
labels=["MBANK/fixed_rate";"MBANK/logit_spread";"CBANK/fixed_rate";"CBANK/logit_spread"];
write_rows("Diagnostic_note_epsilon",labels, ...
    [epsilonNote.fixed_bond,epsilonNote.joint],["FixedBondCEPercent","JointCEPercent"]);
    function write_rows(id,labels,numbers,columns)
        stem=id;
        if id~="Diagnostic_note_epsilon", stem="Table_"+id; end
        layout=fullfile(fileparts(mfilename('fullpath')),"layouts",stem+".tex");
        source=erase(string(fileread(layout)),char(13));
        cells=format_cells(id,labels,numbers);
        tex=replace(source,"{{"+labels+"}}",join(cells," & ",2));
        writelines(splitlines(strip(tex,'right')),fullfile(out,stem+".tex"));
        cells=erase(cells,["$","{,}"]);
        cells=regexprep(cells,'\\times10\^\{(-?\d+)\}','e$1');
        rows=addvars(array2table(cells,VariableNames=columns),labels,'Before',1,'NewVariableNames','PaperRow');
        writetable(rows,fullfile(out,stem+".csv"));
    end
end

function cells=format_cells(id,labels,x)
switch id
    case "1"
        % Table 1 uses parameter-specific precision and two fractional elasticities.
        cells=strings(size(x));
        for j=1:numel(labels)
            switch labels(j)
                case {"epss","etas"}
                    [num,den]=rat(x(j),1e-12);
                    cells(j)=num+"/"+den;
                case {"sig","lams","thc","as","pis","Rms"}
                    cells(j)=compose("%.0f",x(j));
                case "iot"
                    cells(j)=compose("%.1f",x(j));
                case {"vphi","del","Rrs"}
                    cells(j)=compose("%.3f",x(j));
                case "v"
                    cells(j)=compose("%.4f",x(j));
                case {"phii","mur","mum"}
                    cells(j)=compose("%.6f",x(j));
                otherwise
                    cells(j)=compose("%.2f",x(j));
            end
        end
    case {"D.1","E.4","E.5"}
        cells=reshape(compose("%.0f",x(:)),size(x));
        cells(:,4)=regexprep(cells(:,4),'(\d)(?=(\d{3})+$)','$1{,}');
        cells(:,5)=compose("%.4f",x(:,5));
    case {"3","C.1","E.2"}
        cells=reshape(compose("%.3f",x(:)),size(x));
    otherwise
        cells=reshape(compose("%.6f",x(:)),size(x));
        if id=="E.1" || id=="E.3"
            for j=find(x~=0 & abs(x)<0.5e-6)'
                parts=split(compose("%.2e",x(j)),"e");
                cells(j)="$"+parts(1)+"\times10^{"+str2double(parts(2))+"}$";
            end
        end
end
end
