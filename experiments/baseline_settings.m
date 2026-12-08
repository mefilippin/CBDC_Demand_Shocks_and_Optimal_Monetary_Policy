function config=baseline_settings(scenario, profile, inputFile)
% Accepted common calibration; change the selected sensitivity parameter only.
arguments
    scenario (1,1) string {mustBeMember(scenario,["MBANK_base","MBANK_lowl","MBANK_highl","CBANK_base","CBANK_lowl","CBANK_highl","MBANK_eps_1_3","MBANK_eps_1_20","CBANK_eps_1_3","CBANK_eps_1_20"])}
    profile (1,1) string {mustBeMember(profile,["irf","welfare"])}
    inputFile (1,1) string = fullfile(fileparts(mfilename('fullpath')),'inputs','accepted_v1.mat')
end
saved=load(inputFile,'inputs','steady_guesses');
bank=extractBefore(scenario,'_'); config=saved.inputs.(bank+"_base");
guess_scenario=scenario;
if contains(scenario,"_eps_"), guess_scenario=bank+"_base"; end
config.steady_guess=saved.steady_guesses.(guess_scenario);
config.scenario=scenario; config.bank=bank; config.profile=profile; config.regime="fixed_rate";
lambda=1; if endsWith(scenario,"lowl"), lambda=.9; elseif endsWith(scenario,"highl"), lambda=1.1; end
config.parameters(config.parameter_names=="lams")=lambda;
config.steady_guess(config.variable_names=="lam")=lambda;
if contains(scenario,"_eps_")
    epsilon=1/3; if endsWith(scenario,"_1_20"), epsilon=1/20; end
    config.parameters(config.parameter_names=="epss")=epsilon;
    config.steady_guess(config.variable_names=="eps")=epsilon;
end
if profile=="irf"
    config.parameters(config.parameter_names=="ea_std")=.01;
    config.parameters(config.parameter_names=="thp")=1.5;
    config.parameters(config.parameter_names=="thy")=.2;
    config.parameters(config.parameter_names=="rhR")=.5;
end
end
