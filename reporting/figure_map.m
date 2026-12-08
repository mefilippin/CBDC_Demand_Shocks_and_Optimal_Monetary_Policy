function map = figure_map()
% Display order in the manuscript.
number = ["1";"2";"A.1";"B.1";"B.2";"E.1";"E.2";"E.3";"E.4";"E.5";"E.6";"E.7";"E.8"];
scenario = ["MBANK_base";"CBANK_base";"MBANK_base";"MBANK_base";"CBANK_base"; ...
    "MBANK_lowl";"MBANK_highl";"CBANK_lowl";"CBANK_highl"; ...
    "MBANK_eps_1_3";"MBANK_eps_1_20";"CBANK_eps_1_3";"CBANK_eps_1_20"];
shock = ["el";"el";"ea";"ee";"ee";"el";"el";"el";"el";"ee";"ee";"ee";"ee"];
map = table(number,scenario,shock);
end
