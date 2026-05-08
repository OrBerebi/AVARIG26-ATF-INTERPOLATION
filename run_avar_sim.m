% main_run_iwanc_simulations.m
clear; clc; 
close all;

base_path = string(pwd);
startup_script(base_path); 

% =========================================================================
% === CENTRALIZED CONFIGURATION PANEL ===
% =========================================================================

% 1. Interpolation Methods to Evaluate Simultaneously
interp_methods = ["OBTA_NN", "SUpDEq_NN", "TIK_SH"]; 

% 2. Processing Sample Rate
fs_proc = 16e3; 

% 3. Array Configuration (ARIA Array)
arraysetup.M            = 7;
arraysetup.arrayType    = 6;
arraysetup.sphereType   = "rigid";
arraysetup.fs           = fs_proc; 
[arraysetup.th_array, ~, arraysetup.ph_array, arraysetup.r_array] = ...
    BSM_toolbox.GetArrayPositions(arraysetup.arrayType, arraysetup.M, 0);

% Define dynamic path for the unified run
results_dir_path = sprintf("%s/results/06_05_Unified_Monte_Carlo_Simulations/", base_path);
if ~exist(results_dir_path, 'dir'), mkdir(results_dir_path); end

% =========================================================================
% Define Conditions (Starting with Anechoic)
fov_conditions = ["Inside"];
%drr_conditions = [999]; % 999 = Infinity (Anechoic)
%drr_conditions = [0]; % 999 = Infinity (Anechoic)

%room_types = ["small"]; % Doesn't matter much for Anechoic
%target_counts = [1, 2]; % Simplify test to 1 and 2 targets for speed
drr_conditions = [999];
room_types = ["small"];
target_counts = [1,2,3];

fprintf('Starting Automated Unified Pipeline...\n');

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
        
        data_dir       = fullfile(results_dir_path, sprintf('simulation_data_%s', cond_name));
        results_dir    = fullfile(results_dir_path, sprintf('evaluation_results_%s', cond_name));
        scenarios_file = fullfile(results_dir_path, sprintf('simulation_scenarios_%s.mat', cond_name));
        results_txt    = fullfile(results_dir_path, sprintf('Extraction_Results_%s.txt', cond_name));
        
        % --- STAGE 1: Generate (Agnostic to Interp Method) ---
        %monte_carlo_01_generate_data(base_path, drr_val, fov_cond, room_types, target_counts, data_dir, scenarios_file, arraysetup);
        
        % --- STAGE 2: Evaluate (Runs ALL Interp Methods) ---
        %monte_carlo_02_evaluate_data(base_path, data_dir, scenarios_file, results_dir, arraysetup, fs_proc, interp_methods);
        
        % --- STAGE 3: Analyze (Plots 6 Lines Per Grid) ---
        monte_carlo_03_analysis_data(base_path, results_dir, results_txt, cond_name, true, fs_proc);
        
    end
end

fprintf('\n=== ALL SIMULATIONS COMPLETE ===\n');