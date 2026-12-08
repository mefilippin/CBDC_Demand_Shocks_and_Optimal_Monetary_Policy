function render_figure(irfs,row,folder)
% The production renderer uses the same units, policy order and 35 displayed quarters.
select=@(t) t(t.Scenario==row.scenario & t.Shock==row.shock,:);
work=fullfile(folder,"plot_"+row.number); mkdir(work);
actual=report_figures(select(irfs),work);
actual=sortrows(actual,["Panel","Policy","Quarter"]);
stem="Figure_"+row.number;
movefile(fullfile(work,"figures","irf_"+row.scenario+"_"+row.shock+".pdf"),fullfile(folder,stem+".pdf"));
writetable(actual,fullfile(folder,stem+".csv"));
% Only this call's newly created rendering intermediates are removed.
rmdir(work,'s');
end
