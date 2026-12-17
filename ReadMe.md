Matlab code and datasets are associated with the paper: I. Kopriva, I. Jerić, M. Popović Hadžija, and Lidija Brkljačić, "Maximum A-Priori Data Adaptive Sparse Nonnegative Least Squares for Untargeted Metabolic Profiling of 1H Nuclear Magnetic Resonance Spectra of Human Urine," arXiv 2612.25780. http://arxiv.org/abs/2612.25780

** Main script:** 
DA_S_NNLS_untargeted_metabolic profiling_1HNMR_spectra_of_urine.m
** Calling functions:**

Fast_proximal_gradient_data_adapted_NNLS.m 
% see Algorithm 2 in Supporting Information
 params_DANNLS_scenarios.m 
% parameters for 22 scenarios of data adaptive proximal operator, see Supporting Information

 **Data**
pcnames_cell.mat   % cell array with names of pure components contained in the library
PC_library_frequency_domain_real_part.mat  
% real parts of frequency domain 1H NMR pure components spectra 

% real parts of frequency domain 1H NMR spectra of urine of 62 subjects with T2DM and 62  control subjects
Mixture_diabetes_frequency_real_part.mat
Mixture_control_frequency_real_part.mat


