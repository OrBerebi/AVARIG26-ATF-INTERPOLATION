% main_run_iwanc_simulations.m
clear; clc; 
close all;

base_path = string(pwd);
startup_script(base_path); 

% =========================================================================
% === CENTRALIZED CONFIGURATION PANEL ===
% =========================================================================

% 1. Interpolation Method to Evaluate
interp_method = 'TIK_SH'; % 'OBTA_NN', 'SUpDEq_NN', or 'TIK_SH'

% 2. Processing Sample Rate
fs_proc = 16e3; 

% 3. Array Configuration (ARIA Array)
arraysetup.M            = 7;
arraysetup.arrayType    = 6;
arraysetup.sphereType   = "rigid";
arraysetup.fs           = fs_proc; 
[arraysetup.th_array, ~, arraysetup.ph_array, arraysetup.r_array] = ...
    BSM_toolbox.GetArrayPositions(arraysetup.arrayType, arraysetup.M, 0);

% Define dynamic path to prevent overwriting different method results
results_dir_path = sprintf("%s/results/01_May_2026_monte_carlo_%s/", base_path, lower(interp_method));
mkdir(results_dir_path);
results_txt_file = fullfile(results_dir_path, sprintf('Extraction_Results_%s.txt', interp_method));

% =========================================================================

% Define Conditions
%fov_conditions = ["Inside", "Outside"];

fov_conditions = ["Inside"];
% Use 999 to represent 'Infinity' (Direct-only)
drr_conditions = [999, 12, 6, 0]; 

%drr_conditions = [999]; 
room_types = ["small","medium","large"];
target_counts = [1,2,3];

fprintf('Starting Automated Pipeline for %s...\n', interp_method);

for f = 1:length(fov_conditions)
    for d = 1:length(drr_conditions)
        
        fov_cond = fov_conditions(f);
        drr_val = drr_conditions(d);
        
        if drr_val == 999
            cond_name = sprintf('FoV_%s_DRR_Inf', fov_cond);
        else
            cond_name = sprintf('FoV_%s_DRR_%ddB', fov_cond, drr_val);
        end
        
        fprintf('\n******************************************************\n');
        fprintf('RUNNING CONDITION: %s\n', cond_name);
        fprintf('******************************************************\n');
        
        % Define isolated directories for this specific condition
        data_dir       = fullfile(results_dir_path, sprintf('simulation_data_%s', cond_name));
        results_dir    = fullfile(results_dir_path, sprintf('evaluation_results_%s', cond_name));
        scenarios_file = fullfile(results_dir_path, sprintf('simulation_scenarios_%s.mat', cond_name));
        
        % --- STAGE 1: Generate ---
        % Passed arraysetup explicitly!
        monte_carlo_01_generate_data(base_path, drr_val, fov_cond, room_types, target_counts, data_dir, scenarios_file, arraysetup);
        
        % --- STAGE 2: Evaluate ---
        % Passed arraysetup, fs_proc, and interp_method explicitly!
        monte_carlo_02_evaluate_data(base_path, data_dir, scenarios_file, results_dir, arraysetup, fs_proc, interp_method);
        
        % --- STAGE 3: Analyze ---
        plot_flag = true; 
        % Passed fs_proc explicitly!
        monte_carlo_03_analysis_data(base_path, results_dir, results_txt_file, cond_name, plot_flag, fs_proc);
        
    end
end

fprintf('\n=== ALL SIMULATIONS COMPLETE ===\n');
fprintf('Results saved to: %s\n', results_txt_file);