function paper_write(path, table)
% Use the canonical round-trip CSV writer; no default writetable rounding.
write_report_csv(path,string(table.Properties.VariableNames),table2cell(table));
end
