% =========================================================================
% SCRIPT: verify_konstantin_metrics.m
% Independent evaluation tool to verify the binaural signals saved in the
% .mat file. Computes NMSE, MagErr, BSD, and Konstantin's LME metric.
% =========================================================================

clear; clc; close all;

% --- 1. Settings & Paths ---
mat_file_path = fullfile(pwd, 'binaural_bsd_evaluation.mat');
save_fig_path = fullfile(pwd, 'Verification_Plots');

if ~exist(save_fig_path, 'dir')
    mkdir(save_fig_path);
end

fprintf('--- Independent Metrics Verification ---\n');
fprintf('Loading Data from: %s\n', mat_file_path);

% --- 2. Load Data ---
load(mat_file_path); % Loads 'results', 'bir_ref', 'fs', 'f_c_bsd', 'az_deg', 'el_deg'

[Q_dirs, nFFT, nEars] = size(bir_ref);
f_axis = linspace(0, fs/2, nFFT/2 + 1)';

% Transform Reference to Frequency Domain
H_ref_f_full = fft(bir_ref, nFFT, 2);
H_ref = H_ref_f_full(:, 1:nFFT/2+1, :); % [Dirs x Freqs x 2 Ears]

% Prepare ERB for BSD (matches the main pipeline)
f_band_bsd = [20, 8000];
ERBstruct = prepare_ERB(f_band_bsd, fs);

% --- 3. Evaluate Metrics ---
algos = fieldnames(results);
eval_data = struct();

for a = 1:length(algos)
    algo_name = algos{a};
    methods = fieldnames(results.(algo_name));
    
    for m = 1:length(methods)
        method_name = methods{m};
        conditions = fieldnames(results.(algo_name).(method_name));
        
        for c = 1:length(conditions)
            cond = conditions{c};
            fprintf('Processing: %s | %s | %s\n', algo_name, method_name, cond);
            
            % Extract Test BIR and Transform to Frequency Domain
            bir_test = results.(algo_name).(method_name).(cond).bir;
            H_test_f_full = fft(bir_test, nFFT, 2);
            H_test = H_test_f_full(:, 1:nFFT/2+1, :);
            
            % =========================================================
            % 1. KONSTANTIN'S LME METRIC (Log-Magnitude Error)
            % Formula: | 20 * log10( |V_ref| / |V_hat| ) |
            % =========================================================
            % Numerically stable formulation to prevent -Inf crashes
            LME_matrix = abs(20 * log10(abs(H_ref) + 1e-12) - 20 * log10(abs(H_test) + 1e-12));
            
            % LME Frequency Curve: Average across Directions (Dim 1) and Ears (Dim 3)
            LME_freq = squeeze(mean(mean(LME_matrix, 1), 3)); 
            
            % LME Spatial Map: Average across Frequencies (Dim 2) and Ears (Dim 3)
            LME_spatial = squeeze(mean(mean(LME_matrix, 2), 3));
            
            % =========================================================
            % 2. NMSE & MagErr (Matching anechoic_analysis.m)
            % =========================================================
            err_sq     = abs(H_test - H_ref).^2;
            mag_err_sq = abs(abs(H_test) - abs(H_ref)).^2;
            ref_sq     = abs(H_ref).^2;
            
            % Average across Directions (Dim 1) and Ears (Dim 3)
            mse_freq_mean = squeeze(mean(mean(err_sq, 1), 3));
            mag_freq_mean = squeeze(mean(mean(mag_err_sq, 1), 3));
            ref_freq_mean = squeeze(mean(mean(ref_sq, 1), 3));
            
            NMSE_freq   = 10 * log10(mse_freq_mean ./ (ref_freq_mean + 1e-12) + 1e-12);
            MagErr_freq = 10 * log10(mag_freq_mean ./ (ref_freq_mean + 1e-12) + 1e-12);
            
            % =========================================================
            % 3. BSD Metric (via get_gammatone)
            % =========================================================
            [bsd_raw, f_c] = get_gammatone(H_ref, H_test, f_band_bsd, fs, ERBstruct);
            
            % FIX: bsd_raw is shaped [Bands x Directions x Ears]
            % Average across Directions (Dim 2) and Ears (Dim 3)
            BSD_freq = squeeze(mean(mean(bsd_raw, 2), 3));
            
            % Save to struct
            eval_data.(algo_name).(method_name).(cond).LME_freq = LME_freq;
            eval_data.(algo_name).(method_name).(cond).LME_spatial = LME_spatial;
            eval_data.(algo_name).(method_name).(cond).NMSE_freq = NMSE_freq;
            eval_data.(algo_name).(method_name).(cond).MagErr_freq = MagErr_freq;
            eval_data.(algo_name).(method_name).(cond).BSD_freq = BSD_freq;
        end
    end
end

% --- 4. Plotting & Saving ---
fprintf('\nGenerating and Saving Figures...\n');
cond_to_plot = 'measured'; % Adjust this if you want to plot N3 or N5
methods_to_plot = fieldnames(eval_data.COMPASS);
colors = lines(length(methods_to_plot));
[AZ_grid, EL_grid] = meshgrid(linspace(-180, 180, 360), linspace(-90, 90, 180));

for a = 1:length(algos)
    algo_name = algos{a};
    
    % --- Figure 1: Frequency Curves (LME, NMSE, MagErr, BSD) ---
    fig_freq = figure('Name', sprintf('%s - Frequency Metrics', algo_name), 'Color', 'w', 'Position', [100, 100, 1400, 350]);
    t_freq = tiledlayout(1, 4, 'Padding', 'compact', 'TileSpacing', 'compact');
    
    metrics = {'LME_freq', 'NMSE_freq', 'MagErr_freq', 'BSD_freq'};
    titles = {'LME (Konstantin)', 'NMSE', 'Magnitude Error', 'BSD'};
    
    for i = 1:length(metrics)
        nexttile; hold on; grid on;
        metric_name = metrics{i};
        
        for m = 1:length(methods_to_plot)
            method_name = methods_to_plot{m};
            if ~isfield(eval_data.(algo_name).(method_name), cond_to_plot), continue; end
            
            y_data = eval_data.(algo_name).(method_name).(cond_to_plot).(metric_name);
            x_data = f_axis; 
            if strcmp(metric_name, 'BSD_freq'), x_data = f_c; end % Ensure BSD uses the ERB band axis
            
            plot(x_data, y_data, 'LineWidth', 2, 'Color', colors(m,:), 'DisplayName', strrep(method_name, '_', '\_'));
        end
        
        set(gca, 'XScale', 'log');
        if strcmp(metric_name, 'BSD_freq')
            xlim([20, f_band_bsd(2)]);
        else
            xlim([20, fs/2]);
        end
        xlabel('Frequency (Hz)', 'FontWeight', 'bold');
        ylabel('Error (dB)', 'FontWeight', 'bold');
        title(titles{i}, 'FontSize', 12);
        if i == 1, legend('Location', 'northwest', 'FontSize', 9); end
    end
    sgtitle(sprintf('%s Metrics (Condition: %s)', algo_name, cond_to_plot), 'FontSize', 14, 'FontWeight', 'bold');
    
    % Save Figure 1
    savefig(fig_freq, fullfile(save_fig_path, sprintf('%s_Frequency_Metrics_%s.fig', algo_name, cond_to_plot)));
    
    % --- Figure 2: Spatial LME Maps ---
    fig_map = figure('Name', sprintf('%s - Spatial LME', algo_name), 'Color', 'w', 'Position', [150, 500, 400 * length(methods_to_plot), 350]);
    t_map = tiledlayout(1, length(methods_to_plot), 'Padding', 'compact', 'TileSpacing', 'compact');
    
    for m = 1:length(methods_to_plot)
        method_name = methods_to_plot{m};
        if ~isfield(eval_data.(algo_name).(method_name), cond_to_plot), continue; end
        
        lme_spatial_data = eval_data.(algo_name).(method_name).(cond_to_plot).LME_spatial;
        ERR_grid = griddata(az_deg, el_deg, lme_spatial_data, AZ_grid, EL_grid, 'natural');
        
        ax = nexttile;
        contourf(AZ_grid, EL_grid, ERR_grid, 100, 'LineColor', 'none');
        colormap(ax, 'turbo'); clim([0, 15]); % Adjust limit if needed
        grid on; set(gca, 'Layer', 'top');
        xticks([-180, -90, 0, 90, 180]); yticks([-90, 0, 90]);
        
        if m == 1
            xticklabels({'-180', '-90 (L)', '0 (F)', '90 (R)', '180'});
            yticklabels({'-90 (Down)', '0 (Ear)', '90 (Up)'});
            ylabel('Elevation (Deg)', 'FontWeight', 'bold');
        else
            xticklabels({'-180', '-90', '0', '90', '180'});
            yticklabels({});
        end
        xlabel('Azimuth (Deg)', 'FontWeight', 'bold');
        title(strrep(method_name, '_', '\_'), 'FontSize', 12);
    end
    cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = 'LME Error (dB)';
    sgtitle(sprintf('%s Spatial LME Map (Condition: %s)', algo_name, cond_to_plot), 'FontSize', 14, 'FontWeight', 'bold');
    
    % Save Figure 2
    savefig(fig_map, fullfile(save_fig_path, sprintf('%s_Spatial_LME_Map_%s.fig', algo_name, cond_to_plot)));
end

fprintf('\nVerification Complete! All .fig files saved to: %s\n', save_fig_path);