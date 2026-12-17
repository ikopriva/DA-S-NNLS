
clear all; close all; clc

addpath(genpath('.\fdr_bh'));

% DA_S_NNLS_untargeted_metabolic_profiling_1HNMR_spectra_of_urine

load_flag = 0;  % 0 - estimate concentrations
                % 1 - load results from disk

norm_reg_flag = 1;  % 0 - fixed regularization constant
                    % 1 - norm based regularization; 0 - norm scaling                 

load pcnames_cell     % cell array with names of 348 pure components stored in the library

load PC_library_frequency_domain_real_part % real part of Fourier spectra of pure commponents
pclib_real_tr=transpose(pclib_frequency_real_part);

[N M] = size(pclib_real_tr);

scenario = 11;  % 1 to 22
paras_scenario = params_DANNLS_scenarios(scenario);
scale = paras_scenario.scale;
nn = paras_scenario.n;
sigma = paras_scenario.sigma;

if load_flag == 0
    load Mixture_diabetes_frequency_real_part
    load Mixture_control_frequency_real_part

    if norm_reg_flag == 1
        alpha = 1e-10;
    else
        alpha = 1e-20;
    end

    h_samples = waitbar(0,'Processing diabetes samples. Please wait ...')
    for n=1:size(Mixture_diabetes_frequency_real_part,2)
        waitbar(n/size(Mixture_diabetes_frequency_real_part,2),h_samples)

        y = Mixture_diabetes_frequency_real_part(:,n);
        if norm_reg_flag == 1
            alpha_reg = alpha*norm(y);
        else
            y=y/norm(y);
            alpha_reg =  alpha;
        end

        % DA-S-NNLS
        options = struct('alpha',alpha_reg, 'delta',sigma,'n',nn,'err_thr',1e-12,'iter_max',10000,'scaling',scale);
        [x,error] = Fast_proximal_gradient_data_adapted_NNLS(y,pclib_real_tr,options);

        fit_diabetes_dasnnls(n,1) =  1- norm(y-pclib_real_tr*x)/norm(y)
        P_d(:,n)=x/sum(x); % Normalize to unit L1 norm for percentage interpretation
    end
    close(h_samples)

    h_samples = waitbar(0,'Processing control samples. Please wait ...')
    for n=1:size(Mixture_control_frequency_real_part,2)
        waitbar(n/size(Mixture_control_frequency_real_part,2),h_samples)

        y = Mixture_control_frequency_real_part(:,n);
        if norm_reg_flag == 1
            alpha_reg = alpha*norm(y);
        else
            y=y/norm(y);
            alpha_reg =  alpha;
        end

        % DA-S-NNLS
        options = struct('alpha',alpha_reg, 'delta',sigma,'n',nn,'err_thr',1e-10,'iter_max',10000,'scaling',scale);
        [x,error] = Fast_proximal_gradient_data_adapted_NNLS(y,pclib_real_tr,options);

        fit_control_dasnnls(n,1) =  1- norm(y-pclib_real_tr*x)/norm(y)
        P_c(:,n)=x/sum(x); % Normalize to unit L1 norm for percentage interpretation
    end
    close(h_samples)

    %
    display('Total fits diabetes:')
    mean(fit_diabetes_dasnnls,1)
    std(fit_diabetes_dasnnls,1)

    display('Total fits control:')
    mean(fit_control_dasnnls,1)
    std(fit_control_dasnnls,1)

    if norm_reg_flag == 1
        filename = strcat('Scenario_',num2str(scenario),'_sample_adaptive_reg_const');
    else
        filename = strcat('Scenario_',num2str(scenario),'_fixed_reg_const');
    end

    save(filename,"P_d","P_c");

    pause

elseif load_flag == 1
    if norm_reg_flag == 1
    filename = strcat('Scenario_',num2str(scenario),'_sample_adaptive_reg_const');
    else
        filename = strcat('Scenario_',num2str(scenario),'_fixed_reg');
    end
    load(filename)
end

i_diab = 0; i_cont = 0;  
for m=1:size(pclib_real_tr,2)
    [p,h] = ranksum(P_d(m,:),P_c(m,:));
    if h == 1  % hypothesis on equal medians is rejected
        if mean(P_d(m,:)) > mean(P_c(m,:))
            i_diab = i_diab + 1;
            R_d(i_diab,:)=P_d(m,:);
            ind_diab(i_diab)=m;
            p_diab(i_diab)=p;
        else
            i_cont = i_cont + 1;
            R_c(i_cont,:)=P_c(m,:);
            ind_cont(i_cont)=m;
            p_cont(i_cont) = p;
        end
    end

    Mean_diabetes(m)=mean(P_d(m,:));
    Mean_control(m)=mean(P_c(m,:));
    Std_diabetes(m)=std(P_d(m,:));
    Std_control(m)=std(P_c(m,:));
end

% Analysis of statistical significance - diabetes discriminative
[p_diab_s, ind_diab_s] = sort(p_diab);
[h, crit_p, adj_ci_cvrg, adj_p_diab]=fdr_bh(p_diab_s,0.05);
ind_diab = ind_diab(ind_diab_s);
pc_names_diab = pcnames_cell(ind_diab);
proportions_diabetes_mean = 100*Mean_diabetes(ind_diab);
proportions_diabetes_std = 100*Std_diabetes(ind_diab);

% Analysis of statistical significance - control discriminative
[p_cont_s, ind_cont_s] = sort(p_cont);
[h, crit_p, adj_ci_cvrg, adj_p_cont]=fdr_bh(p_cont_s,0.05);
ind_cont = ind_cont(ind_cont_s);
pc_names_cont = pcnames_cell(ind_cont);
Proportions_control_mean = 100*Mean_control(ind_cont);
Proportions_control_std = 100*Std_control(ind_cont);

if norm_reg_flag == 1
    filename = strcat('Scenario_',num2str(scenario),'_Results_sample_adaptive_reg_const');
else
    filename = strcat('Scenario_',num2str(scenario),'_Results_fixed_reg_const');
end

save(filename,"P_d","P_c","Mean_diabetes","Mean_control",...
    "pc_names_diab","pc_names_cont","Proportions_diabetes_mean",...
    "Proportions_diabetes_std","Proportions_control_mean","Proportions_control_std",...
    "adj_p_cont","adj_p_diab","fit_control_dannls","fit_diabetes_dannls");


