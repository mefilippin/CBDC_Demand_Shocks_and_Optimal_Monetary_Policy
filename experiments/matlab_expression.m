function expression = matlab_expression(values)
% Encode string arguments for a child MATLAB command, without shell quotes.
if isempty(values)
    expression = "strings(1,0)";
else
    literals = "string('" + replace(values, "'", "''") + "')";
    expression = "[" + join(literals, ',') + "]";
end
end
