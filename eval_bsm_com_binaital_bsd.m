% =========================================================================
% SCRIPT: evaluate_binaural_compass_bsm.m
% 1. Generates True Binaural Signals for COMPASS-BSM and Standard BSM.
% 2. Evaluates Left and Right Ear BSD independently across ALL conditions.
% 3. Saves the full evaluation matrix to 'binaural_bsd_evaluation.mat'.
% 4. Plots 2D Spatial Maps and Frequency Curves for a specified condition.
% =========================================================================

clear; clc; close all;

% --- 1. Settings & Paths ---
mat_file_path  = fullfile(pwd, 'ATF', 'atfs_upsampled_supdeq.mat');
hrtf_file_path = fullfile(pwd, 'HRTF', 'HRIR_L2702_koln.sofa'); 

condition_to_plot = 'N3'; % Which condition to visualize after calculating everything

fprintf('--- Binaural COMPASS-BSM & Standard BSM Evaluation ---\n');

% --- 2. Load ATF Data ---
fprintf('Loading ATF Data...\n');
loaded_data = load(mat_file_path);
fields = fieldnames(loaded_data);
ATF = loaded_data.(fields{1}); 

if isfield(ATF, 'fs'), fs = ATF.fs; else, fs = 16000; end

v_t_ref = ATF.data.reference.atf; 
nFFT = 2^(nextpow2(size(v_t_ref, 1))+2);
f_axis = linspace(0, fs/2, nFFT/2 + 1)';

V_f_ref = fft(v_t_ref, nFFT, 1);
V_ref = permute(V_f_ref(1:nFFT/2+1, :, :), [3, 2, 1]); % [Mics x Dirs x Freqs]

% Extract Spatial Coordinates
az_rad = ATF.target_grid.phi;
el_rad = ATF.target_grid.theta;
az_deg = mod(rad2deg(az_rad(:)) + 180, 360) - 180; % Wrap -180 to 180
el_deg = 90 - rad2deg(el_rad(:));                  % Colatitude to Elevation
Q_dirs = length(az_deg);

% --- 3. Load and Interpolate HRTF Data (via Spherical Harmonics) ---
fprintf('Loading and Interpolating HRTF Data...\n');
hobj = sofaToEaro(hrtf_file_path);
hobj.shutUp = true;

% 1. Resample if necessary to match ATF
if hobj.fs ~= fs
    hobj = hobj.resampleData(fs);
end

% 2. Apply causal circular shift to match ATF alignment
%hobj.data = circshift(hobj.data, hobj.taps/2, 2);

% 3. Convert to Frequency Domain and Trim Negative Frequencies
hobj_freq = hobj.toFreq(nFFT);
hobj_freq.taps = nFFT;
hobj_freq.data = hobj_freq.data(:, 1:floor(nFFT/2)+1, :);

% 4. Interpolate HRTF to the exact ATF Grid using Spherical Harmonics
N_HRTF = 35; % Standard KU-100 high-order limit
fprintf('Interpolating HRTF to ATF grid (SH Order: %d)...\n', N_HRTF);

th_target = ATF.target_grid.theta(:); % Colatitude (radians)
ph_target = ATF.target_grid.phi(:);   % Azimuth (radians)

hobj_sh = hobj_freq.toSH(N_HRTF, 'SRC');
hobj_interp = hobj_sh.toSpace('SRC', th_target, ph_target);

% 5. Extract the aligned, interpolated Frequency Domain HRTF matrix
H_ref_f = hobj_interp.data; % Exact Shape: [Q_dirs x Freqs x 2 Ears]

% Clean up earo objects to save RAM
clear hobj hobj_freq hobj_sh hobj_interp;

% Setup ERB
f_band_bsd = [20, fs/2]; 
ERBstruct = prepare_ERB(f_band_bsd, fs);

% --- 4. Find Methods and Conditions ---
all_methods = fieldnames(ATF.data);
all_methods(strcmp(all_methods, 'reference')) = [];

fprintf('Found %d Interpolation Methods.\n\n', length(all_methods));

% Master Data Structure
results = struct();

% --- 5. Core Evaluation Loop ---
for m = 1:length(all_methods)
    method_name = all_methods{m};
    conditions = fieldnames(ATF.data.(method_name));
    
    for c = 1:length(conditions)
        cond = conditions{c};
        fprintf('Evaluating Method: %s | Condition: %s...\n', method_name, cond);
        
        % Extract Interpolated ATF
        v_t_hat = ATF.data.(method_name).(cond).atf;
        V_f_hat = fft(v_t_hat, nFFT, 1);
        V_hat = permute(V_f_hat(1:nFFT/2+1, :, :), [3, 2, 1]); % [Mics x Dirs x Freqs]
        
        % Pre-allocate output signals
        H_test_compass = zeros(Q_dirs, nFFT/2+1, 2);
        H_test_bsm     = zeros(Q_dirs, nFFT/2+1, 2);
        
        % -----------------------------------------------------------------
        % ALGORITHM 1: COMPASS-BSM (Local Target Penalty)
        % G = (\hat{V}^H * \hat{V})^-1 * \hat{V}^H * V
        % -----------------------------------------------------------------
        num = sum(conj(V_hat) .* V_ref, 1); 
        den = sum(conj(V_hat) .* V_hat, 1); 
        G = squeeze(num ./ (den + 1e-3)); % [Dirs x Freqs]
        
        % Apply Mono penalty to the Binaural HRTFs
        for d = 1:Q_dirs
            H_test_compass(d, :, 1) = G(d, :) .* squeeze(H_ref_f(d, :, 1));
            H_test_compass(d, :, 2) = G(d, :) .* squeeze(H_ref_f(d, :, 2));
        end

        % MagLS Settings
        f_cut_magLS = 1500;
        f_ratio = 2^0.25;
        f_low = f_cut_magLS / f_ratio;
        f_high = f_cut_magLS * f_ratio;
        toa_samples = 26; % Delay injection
                
        % -----------------------------------------------------------------
        % ALGORITHM 2: STANDARD BSM WITH MAGLS & TOA INJECTION
        % -----------------------------------------------------------------
        c_prev_l_raw = zeros(size(V_hat, 1), 1);
        c_prev_r_raw = zeros(size(V_hat, 1), 1);

        for f = 1:nFFT/2+1
            current_freq = f_axis(f);
            V_hat_f = V_hat(:, :, f); 
            V_ref_f = V_ref(:, :, f); 
            h_l = squeeze(H_ref_f(:, f, 1)); % [Dirs x 1]
            h_r = squeeze(H_ref_f(:, f, 2));
            
            % Compute Regularized Inverse Matrix once per bin
            R_v = V_hat_f * V_hat_f';
            %lambda_reg = 1e-6 * trace(R_v)/size(R_v,1) + 1e-12;
            lambda_reg = 1e-3;
            inv_mat = pinv(R_v + lambda_reg * eye(size(R_v,1)));
            
            % Helper Functions for clean inline math
            calc_ls = @(h_target) inv_mat * (V_hat_f * conj(h_target));
            calc_magls = @(h_target, c_prev) inv_mat * (V_hat_f * conj(abs(h_target) .* exp(1j * angle(c_prev' * V_hat_f).')));
            
            % ToA Phasor
            bin_idx = f - 1; 
            phasor = exp(1j * 2 * pi * bin_idx * (toa_samples / nFFT));

            % --- MagLS Routing Logic ---
            if current_freq < f_low
                % Pure LS
                c_l = calc_ls(h_l);
                c_r = calc_ls(h_r);
                c_prev_l_raw = c_l;
                c_prev_r_raw = c_r;
                
            elseif current_freq > f_high
                % Pure MagLS with ToA Injection
                c_l_raw = calc_magls(h_l, c_prev_l_raw);
                c_r_raw = calc_magls(h_r, c_prev_r_raw);
                c_prev_l_raw = c_l_raw;
                c_prev_r_raw = c_r_raw;
                
                c_l = c_l_raw * phasor;
                c_r = c_r_raw * phasor;
                
            else
                % Crossfade Region
                c_ls_l = calc_ls(h_l);
                c_ls_r = calc_ls(h_r);
                
                c_mag_l_raw = calc_magls(h_l, c_prev_l_raw);
                c_mag_r_raw = calc_magls(h_r, c_prev_r_raw);
                
                alpha = (current_freq - f_low) / (f_high - f_low);
                
                % State Tracking (Unshifted)
                c_prev_l_raw = (1 - alpha) * (c_ls_l * conj(phasor)) + alpha * c_mag_l_raw;
                c_prev_r_raw = (1 - alpha) * (c_ls_r * conj(phasor)) + alpha * c_mag_r_raw;
                
                % Output Mix
                c_l = (1 - alpha) * c_ls_l + alpha * (c_mag_l_raw * phasor);
                c_r = (1 - alpha) * c_ls_r + alpha * (c_mag_r_raw * phasor);
            end
            
            % Apply final filters to the True Mic Signals (V_ref_f)
            H_test_bsm(:, f, 1) = (c_l' * V_ref_f).';
            H_test_bsm(:, f, 2) = (c_r' * V_ref_f).';
        end
        
        % -----------------------------------------------------------------
        % COMPUTE BINAURAL BSD
        % -----------------------------------------------------------------
        [bsd_raw_compass, f_c_bsd] = get_gammatone(H_ref_f, H_test_compass, f_band_bsd, fs, ERBstruct);
        [bsd_raw_bsm, ~]           = get_gammatone(H_ref_f, H_test_bsm, f_band_bsd, fs, ERBstruct);
        
        % Save Left and Right independently! -> Transposed to [Dirs x Bands]
        results.COMPASS.(method_name).(cond).bsd_L = squeeze(bsd_raw_compass(:, :, 1)).'; 
        results.COMPASS.(method_name).(cond).bsd_R = squeeze(bsd_raw_compass(:, :, 2)).';
        
        results.BSM.(method_name).(cond).bsd_L = squeeze(bsd_raw_bsm(:, :, 1)).';
        results.BSM.(method_name).(cond).bsd_R = squeeze(bsd_raw_bsm(:, :, 2)).';


        % -----------------------------------------------------------------
        % CONVERT TO TIME DOMAIN (Binaural Impulse Responses)
        % -----------------------------------------------------------------
        % 1. Pre-allocate full-spectrum matrices: [Dirs x nFFT x 2 Ears]
        H_full_compass = zeros(Q_dirs, nFFT, 2);
        H_full_bsm     = zeros(Q_dirs, nFFT, 2);
        
        % 2. Fill positive frequencies
        H_full_compass(:, 1:nFFT/2+1, :) = H_test_compass;
        H_full_bsm(:, 1:nFFT/2+1, :)     = H_test_bsm;
        
        % 3. Mirror conjugate for negative frequencies
        H_full_compass(:, nFFT/2+2:end, :) = conj(flip(H_test_compass(:, 2:nFFT/2, :), 2));
        H_full_bsm(:, nFFT/2+2:end, :)     = conj(flip(H_test_bsm(:, 2:nFFT/2, :), 2));
        
        % 4. IFFT to get the real time-domain BIRs
        tmp = real(ifft(H_full_compass, nFFT, 2));
        results.COMPASS.(method_name).(cond).bir = tmp(:,1:2^9,:);
        tmp = real(ifft(H_full_bsm, nFFT, 2));
        results.BSM.(method_name).(cond).bir     = tmp(:,1:2^9,:);

    end
end

% --- 6. Save Data ---
% Convert the Ground-Truth Reference to Time Domain
H_ref_full = zeros(Q_dirs, nFFT, 2);
H_ref_full(:, 1:nFFT/2+1, :) = H_ref_f;
H_ref_full(:, nFFT/2+2:end, :) = conj(flip(H_ref_f(:, 2:nFFT/2, :), 2));
tmp = real(ifft(H_full_bsm, nFFT, 2));
bir_ref = tmp(:,1:2^9,:);

save_name = 'binaural_bsd_evaluation.mat';
fprintf('\nSaving comprehensive results to %s...\n', save_name);
save(save_name, 'results', 'bir_ref', 'fs', 'f_c_bsd', 'az_deg', 'el_deg', '-v7.3');

% =========================================================================
% --- 7. PLOTTING A SPECIFIC CONDITION ---
% =========================================================================
fprintf('Generating Plots for Condition: %s\n', condition_to_plot);

[AZ_grid, EL_grid] = meshgrid(linspace(-180, 180, 360), linspace(-90, 90, 180));
methods_to_plot = fieldnames(results.COMPASS);
num_methods = length(methods_to_plot);

ears = {'L', 'R'};
ear_names = {'Left Ear', 'Right Ear'};

% Ensure uniform color scales across all maps
clim_max = 0;
for m = 1:num_methods
    name = methods_to_plot{m};
    if isfield(results.COMPASS.(name), condition_to_plot)
        max_c = max(mean(results.COMPASS.(name).(condition_to_plot).bsd_L, 2));
        max_b = max(mean(results.BSM.(name).(condition_to_plot).bsd_L, 2));
        clim_max = max([clim_max, max_c, max_b]);
    end
end
%c_limits = [0, max(10, clim_max * 0.9)];
c_limits = [0, 5];

% Create spatial plots for Left and Right ear
for e = 1:2
    ear_str = ears{e};
    
    % Figure: 2D Spatial Maps
    fig_map = figure('Name', sprintf('Spatial Maps (%s) - %s', condition_to_plot, ear_names{e}), ...
                 'Color', 'w', 'Position', [50 + e*50, 100, 450 * num_methods, 700]);
    t_map = tiledlayout(2, num_methods, 'Padding', 'compact', 'TileSpacing', 'compact');
    
    % Figure: Frequency Curves
    fig_curve = figure('Name', sprintf('Freq Curves (%s) - %s', condition_to_plot, ear_names{e}), ...
                 'Color', 'w', 'Position', [100 + e*50, 400, 450 * num_methods, 350]);
    t_curve = tiledlayout(1, num_methods, 'Padding', 'compact', 'TileSpacing', 'compact');
    
    for m = 1:num_methods
        method_name = methods_to_plot{m};
        if ~isfield(results.COMPASS.(method_name), condition_to_plot), continue; end
        
        % Data for this ear
        bsd_compass = results.COMPASS.(method_name).(condition_to_plot).(['bsd_' ear_str]);
        bsd_bsm     = results.BSM.(method_name).(condition_to_plot).(['bsd_' ear_str]);
        
        mean_compass = mean(bsd_compass, 2);
        mean_bsm     = mean(bsd_bsm, 2);
        
        % --- Plot COMPASS Map (Top Row) ---
        figure(fig_map); nexttile(m);
        contourf(AZ_grid, EL_grid, griddata(az_deg, el_deg, mean_compass, AZ_grid, EL_grid, 'natural'), 100, 'LineColor', 'none');
        colormap('turbo'); clim(c_limits); grid on; set(gca, 'Layer', 'top');
        xticks([-180, -90, 0, 90, 180]); yticks([-90, 0, 90]);
        title(sprintf('COMPASS-BSM\n%s', strrep(method_name, '_', '\_')), 'FontSize', 12);
        if m == 1, ylabel(sprintf('Elevation (Deg)\n[ %s ]', ear_names{e}), 'FontWeight', 'bold'); else, yticklabels({}); end
        xticklabels({});
        
        % --- Plot BSM Map (Bottom Row) ---
        figure(fig_map); nexttile(m + num_methods);
        contourf(AZ_grid, EL_grid, griddata(az_deg, el_deg, mean_bsm, AZ_grid, EL_grid, 'natural'), 100, 'LineColor', 'none');
        colormap('turbo'); clim(c_limits); grid on; set(gca, 'Layer', 'top');
        xticks([-180, -90, 0, 90, 180]); yticks([-90, 0, 90]);
        if m == 1
            ylabel('Elevation (Deg)', 'FontWeight', 'bold');
            xticklabels({'-180', '-90 (L)', '0 (F)', '90 (R)', '180'});
        else
            yticklabels({}); xticklabels({'-180', '-90', '0', '90', '180'});
        end
        xlabel('Azimuth (Degrees)', 'FontWeight', 'bold');
        title(sprintf('Standard BSM\n%s', strrep(method_name, '_', '\_')), 'FontSize', 12);
        
        % --- Plot Frequency Curves ---
        figure(fig_curve); nexttile(m); hold on; grid on;
        
        plot(f_c_bsd, mean(bsd_compass, 1), '-', 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 2, 'DisplayName', 'COMPASS Mean');
        plot(f_c_bsd, mean(bsd_bsm, 1), '--', 'Color', [0 0.4470 0.7410], 'LineWidth', 2.5, 'DisplayName', 'Std BSM Mean');
        
        set(gca, 'XScale', 'log'); xlim([20, f_band_bsd(2)]); ylim([0, max(20, max(mean(bsd_compass, 1))*1.5)]);
        xlabel('ERB Center Frequency (Hz)', 'FontWeight', 'bold');
        if m == 1, ylabel('BSD (dB)', 'FontWeight', 'bold'); legend('Location', 'northwest', 'FontSize', 9); end
        title(strrep(method_name, '_', '\_'), 'FontSize', 14);
    end
    
    % Add Colorbars
    figure(fig_map); cb1 = colorbar; cb1.Layout.Tile = 'east'; cb1.Label.String = 'Mean BSD (dB)';
    sgtitle(sprintf('Spatial BSD Distribution - Condition: %s [%s]', condition_to_plot, ear_names{e}), 'FontSize', 16, 'FontWeight', 'bold');
    
    figure(fig_curve);
    sgtitle(sprintf('Perceptual Distortion Across Frequencies - Condition: %s [%s]', condition_to_plot, ear_names{e}), 'FontSize', 16, 'FontWeight', 'bold');
end

fprintf('\nEvaluation Complete!\n');