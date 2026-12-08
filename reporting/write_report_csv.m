function write_report_csv(filename, headers, rows)
% Write UTF-8 CSV with round-trip precision for every saved numeric value.
file = fopen(filename, 'w', 'n', 'UTF-8');
assert(file ~= -1, 'Cannot write report CSV: %s', filename);
cleanup = onCleanup(@() fclose(file));
write_row(cellstr(headers));
for i = 1:size(rows, 1)
    write_row(rows(i, :));
end

    function write_row(values)
        fields = strings(1, numel(values));
        for j = 1:numel(values)
            value = values{j};
            if islogical(value)
                if value, token = "true"; else, token = "false"; end
            elseif isnumeric(value)
                token = string(sprintf('%.17g', value));
            else
                token = string(value);
            end
            fields(j) = '"' + replace(token, '"', '""') + '"';
        end
        fprintf(file, '%s\n', join(fields, ','));
    end
end
