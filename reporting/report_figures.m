function values=report_figures(irfs, output)
% Paper's 4x4 layout with three explicitly labeled CBDC regimes.
folder=fullfile(output,'figures'); mkdir(folder);
variables=["y","c","l","I","z","m","n","r","pi","xz","xn","xm","xr","Rm","R"];
titles=["Output","Consumption","Hours worked","Investments","Liquidity services","CBDC","Deposits","Reserves", ...
    "Inflation","Cost of liquidity","Deposit spread","CBDC spread","Reserve spread","CBDC rate","Bond rate"];
shocks=["el","ee","ea","eet","eg"]; states=["lam","eps","a","etta","g"];
shock_titles=["CBDC benefit","Inverse substitutability","Productivity","Markup","Government spending"];
policies=["logit_spread","fixed_rate","constant_spread"]; colors=[0,0,0;1,0,0;0,.45,.7]; styles=["-","--",":"];
rows=cell(0,8); index=cell(0,4);
for bank=unique(irfs.Scenario,'stable')'
    available=unique(irfs.Shock(irfs.Scenario==bank));
    for s=find(ismember(shocks,available))
        shock=shocks(s); vars=[variables,states(s)]; labels=[titles,shock_titles(s)];
        fig=figure(Visible='off',Theme='light',Color='white',Units='points',Position=[0 0 600 450],DefaultAxesFontName='Arial',DefaultTextFontName='Arial');
        if ~endsWith(bank,"base")
            lambda=unique(irfs.SteadyLevel(irfs.Scenario==bank & irfs.Variable=="lam"));
            sensitivity="lambda = "+sprintf('%.1f',lambda);
            if contains(bank,"_eps_")
                epsilon=unique(irfs.SteadyLevel(irfs.Scenario==bank & irfs.Variable=="eps"));
                sensitivity="epsilon = 1/"+sprintf('%.0f',1/epsilon);
            end
            bank_label="Monopolist banks"; if startsWith(bank,"CBANK"), bank_label="Competitive banks"; end
            annotation(fig,'textbox',[0 .965 1 .03],String=bank_label+" | Steady-state "+sensitivity, ...
                EdgeColor='none',HorizontalAlignment='center',FontName='Arial',FontSize=9,FontWeight='bold',Interpreter='none',Tag='scenario_label');
        end
        handles=gobjects(1,3);
        for panel=1:16
            r=floor((panel-1)/4); column=mod(panel-1,4);
            ax=axes(fig,Units='normalized',Position=[.072+column*.245,.79-r*.21,.18,.135], ...
                FontSize=7,LineWidth=.5,Box='off',XGrid='on',YGrid='on',Color='white',XColor='black',YColor='black', ...
                GridColor=[.82 .82 .82],GridAlpha=1,Tag=vars(panel),XLim=[0 36],XTick=[0 10 20 30],TickDir='out',TickLength=[.02 .02]);
            hold(ax,'on'); limits=0;
            for p=1:3
                data=sortrows(irfs(irfs.Scenario==bank & irfs.Policy==policies(p) & irfs.Shock==shock & irfs.Variable==vars(panel) & irfs.Quarter<=35,:),'Quarter');
                y=data.LevelResponse; unit="Basis points";
                if ismember(vars(panel),["R","Rm","pi","xz","xm","xn","xr"]), y=y*10000;
                else, y=100*y./data.SteadyLevel; unit="Percent"; end
                curve=plot(ax,data.Quarter,y,Color=colors(p,:),LineStyle=styles(p),LineWidth=.9,Tag=policies(p)+"_"+vars(panel));
                if panel==1, handles(p)=curve; end
                limits=[limits;y]; %#ok<AGROW>
                for t=1:height(data), rows(end+1,:)={bank,shock,panel,vars(panel),policies(p),data.Quarter(t),y(t),unit}; end %#ok<AGROW>
            end
            yline(ax,0,'--',Color=[.5 .5 .5],LineWidth=.7,Tag='zero',HandleVisibility='off');
            extent=[min(limits),max(limits)]; span=diff(extent);
            % Avoid magnifying roundoff on economically flat panels; retain every plotted value.
            if span<1e-10, ylim(ax,[-1 1]); else, ylim(ax,extent+[-.05 .05]*span); end
            title(ax,labels(panel),FontSize=8,FontWeight='bold',Color='black',Interpreter='none'); ylabel(ax,unit,FontSize=7);
            if r==3, xlabel(ax,'Quarters',FontSize=7); end
        end
        key=legend(handles([3,2,1]),{'Constant spread (benchmark)','Non-interest-bearing CBDC','Responsive spread'},Orientation='horizontal',Box='off',FontSize=8,Units='normalized');
        key.Position=[.08 .025 .84 .045];
        stem="irf_"+bank+"_"+shock;
        recipe=struct('scenario',bank,'shock',shock,'variables',vars,'titles',labels,'policies',policies, ...
            'colors',colors,'styles',styles,'raw_rounding',false,'flat_panel_span',1e-10,'quarters',35,'saved_quarters',40,'size_points',[600,450]);
        writelines(jsonencode(recipe,PrettyPrint=true),fullfile(folder,stem+"_recipe.json"));
        savefig(fig,fullfile(folder,stem+".fig"));
        exportgraphics(fig,fullfile(folder,stem+".pdf"),ContentType='vector',BackgroundColor='white',Units='points',Width=600,Height=450,Padding='figure');
        exportgraphics(fig,fullfile(folder,stem+".png"),Resolution=200,BackgroundColor='white',Units='points',Width=600,Height=450,Padding='figure'); close(fig);
        main=endsWith(bank,"base") && (ismember(shock,["el","ee"]) || (bank=="MBANK_base" && shock=="ea"));
        index(end+1,:)={bank,shock,main,"figures/"+stem}; %#ok<AGROW>
    end
end
values=cell2table(rows,VariableNames={'Scenario','Shock','Panel','Variable','Policy','Quarter','Value','Unit'});
paper_write(fullfile(output,'figure_index.csv'),cell2table(index,VariableNames={'Scenario','Shock','MainPaper','Stem'}));
paper_write(fullfile(output,'figure_values.csv'),values);
end
