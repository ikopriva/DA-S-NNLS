function [paras_scenario] = params_DANNLS_scenarios(scenario)
%
% (c) Ivica Kopriva, March 2026
%
% This function returns parameters for chosen scenario in DANNLS metabolic profiling problem,
%

switch scenario
    case 1    % soft thresholding operator
        paras_scenario.scale='true';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 1e-3; 
    case 2    % sigma controlled hard thresholding
        paras_scenario.scale='true';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 1e3; 
    case 3         % hard thresholding
        paras_scenario.scale='false';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 1e3;
    case 4           % soft thresholding 
        paras_scenario.scale='true';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 1e-2; 
    case 5
        paras_scenario.scale='true';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 1;
    case 6
        paras_scenario.scale='true';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 10/7;        
    case 7
        paras_scenario.scale='true';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 10;
    case 8          % hard thresholding
        paras_scenario.scale='true';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 1e2;
    case 9
        paras_scenario.scale='false';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 1e-2;
    case 10
        paras_scenario.scale='false';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 10/7;
    case 11
        paras_scenario.scale='false';  
        paras_scenario.n = 1.5;
        paras_scenario.sigma = 7/10;
    case 12
        paras_scenario.scale='false';  
        paras_scenario.n = 1.5;
        paras_scenario.sigma = 1;
    case 13
        paras_scenario.scale='true';  
        paras_scenario.n = 1.5;
        paras_scenario.sigma = 10/7;
    case 14
        paras_scenario.scale='false';  
        paras_scenario.n = 1.5;
        paras_scenario.sigma = 10/7;
    case 15
        paras_scenario.scale='true';  
        paras_scenario.n = 1.5;
        paras_scenario.sigma = 10;
    case 16
        paras_scenario.scale='false';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 100;
    case 17
        paras_scenario.scale='false';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 1; 
    case 18
        paras_scenario.scale='false';  
        paras_scenario.n = 4;
        paras_scenario.sigma = 1; 
    case 19
        paras_scenario.scale='false';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 0.1;
    case 20
        paras_scenario.scale='false';  
        paras_scenario.n = 8;
        paras_scenario.sigma = 0.1;
    case 21
        paras_scenario.scale='false';  
        paras_scenario.n = 1;
        paras_scenario.sigma = 10;
    case 22
        paras_scenario.scale='false';  
        paras_scenario.n = 4;
        paras_scenario.sigma = 10; 
end

end