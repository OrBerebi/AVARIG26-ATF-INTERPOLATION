% =========================================================================
% SCRIPT: eval_bsm_com_binaital_bsd.m
% 1. Generates True Binaural Signals for COMPASS-BSM and Standard BSM.
% 2. Calculates dynamic ToA delay injection using arrayType == 6 logic.
% 3. Applies low-frequency volume normalization (<= 500 Hz).
% 4. Applies Adaptive HF Substitution (> 20 kHz) to prevent log-ratio trap.
% 5. Evaluates BSD, NMSE, MagErr, and LME independently across ALL conditions.
% 6. Saves the normalized evaluation matrix to 'binaural_bsd_evaluation.mat'.
% 7. Plots 4-Panel Metric Curves and Spatial Maps for a selected condition.
% 8. Exports Best, Average, and Worst direction Auralizations.
% =========================================================================

clear; clc; close all;

% --- 1. Settings & Paths ---
mat_file_path  = fullfile(pwd, 'ATF', 'atfs_upsampled_obta.mat');
%mat_file_path  = fullfile(pwd, 'ATF', 'atfs_upsampled_supdeq.mat');
hrtf_file_path = fullfile(pwd, 'HRTF', 'HRIR_L2702_koln.sofa'); 

condition_to_plot = 'N3'; % Change to 'measured' to see the Oracle performance!

fprintf('--- Binaural COMPASS-BSM & Standard BSM Evaluation ---\n');

% --- 2. Load ATF Data ---
fprintf('Loading ATF Data...\n');
loaded_data = load(mat_file_path);
fields = fieldnames(loaded_data);
ATF = loaded_data.(fields{1}); 

if isfield(ATF, 'fs'), fs = ATF.fs; else, fs = 16000; end

v_t_ref = ATF.data.reference.atf; 
nFFT = 2^(nextpow2(size(v_t_ref, 1)));
f_axis = linspace(0, fs/2, nFFT/2 + 1)';

% Frequency bin indices for Cutoffs
[~, cutoff_bin] = min(abs(f_axis - 500));
[~, f_idx_2k]   = min(abs(f_axis - 2000));

V_f_ref = fft(v_t_ref, nFFT, 1);
V_ref = permute(V_f_ref(1:nFFT/2+1, :, :), [3, 2, 1]); % [Mics x Dirs x Freqs]

% Extract Spatial Coordinates
az_rad = ATF.target_grid.phi;
el_rad = ATF.target_grid.theta;
az_deg = mod(rad2deg(az_rad(:)) + 180, 360) - 180; 
el_deg = 90 - rad2deg(el_rad(:));                  
Q_dirs = length(az_deg);

% --- 3. Load and Interpolate HRTF Data (via Spherical Harmonics) ---
fprintf('Loading and Interpolating HRTF Data...\n');
hobj = sofaToEaro(hrtf_file_path);
hobj.shutUp = true;
if hobj.fs ~= fs, hobj = hobj.resampleData(fs); end

hobj_freq = hobj.toFreq(nFFT);
hobj_freq.taps = nFFT;
hobj_freq.data = hobj_freq.data(:, 1:floor(nFFT/2)+1, :);

N_HRTF = 35; 
fprintf('Interpolating HRTF to ATF grid (SH Order: %d)...\n', N_HRTF);

th_target = ATF.target_grid.theta(:); 
ph_target = ATF.target_grid.phi(:);   

hobj_sh = hobj_freq.toSH(N_HRTF, 'SRC');
hobj_interp = hobj_sh.toSpace('SRC', th_target, ph_target);
H_ref_f = hobj_interp.data; % [Q_dirs x Freqs x 2 Ears]
clear hobj hobj_freq hobj_sh hobj_interp;

% =================================================================
% HIGH-FREQUENCY SUBSTITUTION MASK (Adaptive to fs)
% =================================================================
f_nyquist = fs / 2;
f_start = min(20000, 0.85 * f_nyquist); 
f_stop  = f_nyquist; 

[~, idx_start] = min(abs(f_axis - f_start));
[~, idx_stop]  = min(abs(f_axis - f_stop));

fade_len = idx_stop - idx_start + 1;
fade_up = (cos(linspace(pi, 2*pi, fade_len)') + 1) / 2; % 0.0 to 1.0

hf_mix = zeros(nFFT/2+1, 1);
hf_mix(idx_start:idx_stop) = fade_up;

if idx_stop < length(hf_mix)
    hf_mix(idx_stop+1:end) = 1; 
end

hf_mix_3D = reshape(hf_mix, 1, [], 1); % Broadcastable shape

% Setup ERB
f_band_bsd = [20, fs/2]; 
ERBstruct = prepare_ERB(f_band_bsd, fs);

% =========================================================================
% PRE-COMPUTE: Reference HRTF Group Delay (< 2 kHz)
% =========================================================================
H_full_ref = zeros(Q_dirs, nFFT, 2);
H_full_ref(:, 1:nFFT/2+1, :) = H_ref_f;
H_full_ref(:, nFFT/2+2:end, :) = conj(flip(H_ref_f(:, 2:nFFT/2, :), 2));
H_t_ref = real(ifft(H_full_ref, nFFT, 2));

gd_HRTF = group_delay_multi_channel(squeeze(H_t_ref(:, :, 1)).', nFFT); % Left Ear
tau_TOA_HRTF = -1 * mean(mean(gd_HRTF(1:f_idx_2k, :), 1));
fprintf('-> Base HRTF Group Delay (<2kHz): %.2f samples\n\n', -tau_TOA_HRTF);

% --- 4. Find Methods and Conditions ---
all_methods = fieldnames(ATF.data);
all_methods(strcmp(all_methods, 'reference')) = [];
results = struct();

% --- 5. Core Evaluation Loop ---
for m = 1:length(all_methods)
    method_name = all_methods{m};
    
    conditions = fieldnames(ATF.data.(method_name));
    conditions{end+1} = 'measured'; 
    
    for c = 1:length(conditions)
        cond = conditions{c};
        fprintf('Evaluating Method: %s | Condition: %s...\n', method_name, cond);
        
        if strcmp(cond, 'measured')
            V_hat = V_ref; 
        else
            v_t_hat = ATF.data.(method_name).(cond).atf;
            V_f_hat = fft(v_t_hat, nFFT, 1);
            V_hat = permute(V_f_hat(1:nFFT/2+1, :, :), [3, 2, 1]); 
        end
        
        H_test_compass = zeros(Q_dirs, nFFT/2+1, 2);
        H_test_bsm     = zeros(Q_dirs, nFFT/2+1, 2);

        % =================================================================
        % DYNAMIC TOA CALCULATION (Aria Array / ArrayType == 6 Logic)
        % =================================================================
        V_full_hat = zeros(size(V_hat, 1), size(V_hat, 2), nFFT);
        V_full_hat(:, :, 1:nFFT/2+1) = V_hat;
        V_full_hat(:, :, nFFT/2+2:end) = conj(flip(V_hat(:, :, 2:nFFT/2), 3));
        V_t_hat = real(ifft(V_full_hat, nFFT, 3));
        
        gd_ATF = group_delay_multi_channel(squeeze(V_t_hat(2, :, :)).', nFFT); 
        tau_TOA_V = -1 * mean(mean(gd_ATF(1:f_idx_2k, :), 1));
        
        tau_TOA_final = tau_TOA_HRTF - tau_TOA_V;
        toa_samples = -1 * tau_TOA_final;
        
        fprintf('   -> Dynamic ToA | ATF: %.1f | Injection: %.2f samples\n', ...
                -tau_TOA_V, toa_samples);

        % -----------------------------------------------------------------
        % FREQUENCY LOOP: STANDARD BSM & COMPASS-BSM
        % -----------------------------------------------------------------
        f_cut_magLS = 1500;
        f_ratio = 2^0.25;
        f_low = f_cut_magLS / f_ratio;
        f_high = f_cut_magLS * f_ratio;
                
        c_prev_l_raw = zeros(size(V_hat, 1), 1);
        c_prev_r_raw = zeros(size(V_hat, 1), 1);

        for f = 1:nFFT/2+1
            current_freq = f_axis(f);
            V_hat_f = V_hat(:, :, f); 
            V_ref_f = V_ref(:, :, f); 
            h_l = squeeze(H_ref_f(:, f, 1));
            h_r = squeeze(H_ref_f(:, f, 2));
            
            % --- 1. CALCULATE GLOBAL BSM FILTERS ---
            R_v = V_hat_f * V_hat_f';
            lambda_reg = 1e-3;
            inv_mat = pinv(R_v + lambda_reg * eye(size(R_v,1)));
            
            calc_ls = @(h_target) inv_mat * (V_hat_f * conj(h_target));
            calc_magls = @(h_target, c_prev) inv_mat * (V_hat_f * conj(abs(h_target) .* exp(1j * angle(c_prev' * V_hat_f).')));
            
            bin_idx = f - 1; 
            phasor = exp(1j * 2 * pi * bin_idx * (toa_samples / nFFT));

            if current_freq < f_low
                c_l = calc_ls(h_l);
                c_r = calc_ls(h_r);
                c_prev_l_raw = c_l;
                c_prev_r_raw = c_r;
            elseif current_freq > f_high
                c_l_raw = calc_magls(h_l, c_prev_l_raw);
                c_r_raw = calc_magls(h_r, c_prev_r_raw);
                c_prev_l_raw = c_l_raw;
                c_prev_r_raw = c_r_raw;
                c_l = c_l_raw * phasor;
                c_r = c_r_raw * phasor;
            else
                c_ls_l = calc_ls(h_l);
                c_ls_r = calc_ls(h_r);
                c_mag_l_raw = calc_magls(h_l, c_prev_l_raw);
                c_mag_r_raw = calc_magls(h_r, c_prev_r_raw);
                alpha = (current_freq - f_low) / (f_high - f_low);
                
                c_prev_l_raw = (1 - alpha) * (c_ls_l * conj(phasor)) + alpha * c_mag_l_raw;
                c_prev_r_raw = (1 - alpha) * (c_ls_r * conj(phasor)) + alpha * c_mag_r_raw;
                c_l = (1 - alpha) * c_ls_l + alpha * (c_mag_l_raw * phasor);
                c_r = (1 - alpha) * c_ls_r + alpha * (c_mag_r_raw * phasor);
            end
            
            % Save Standard BSM Render
            H_test_bsm(:, f, 1) = (c_l' * V_ref_f).';
            H_test_bsm(:, f, 2) = (c_r' * V_ref_f).';

            % --- 2. COMPASS-BSM (FULL FILTER EVALUATION) ---
            num_f = sum(conj(V_hat_f) .* V_ref_f, 1); 
            den_f = sum(conj(V_hat_f) .* V_hat_f, 1); 
            G_f = num_f ./ (den_f + 1e-3); 
            
            H_compass_direct_l = (G_f.') .* h_l; 
            H_compass_direct_r = (G_f.') .* h_r; 
            
            X_residual = V_ref_f - (V_hat_f .* G_f); 
            
            H_compass_reverb_l = (c_l' * X_residual).'; 
            H_compass_reverb_r = (c_r' * X_residual).'; 
            
            H_test_compass(:, f, 1) = H_compass_direct_l + H_compass_reverb_l;
            H_test_compass(:, f, 2) = H_compass_direct_r + H_compass_reverb_r;
        end
        
        % =================================================================
        % VOLUME NORMALIZATION & HF SUBSTITUTION
        % =================================================================
        H_ref_low = abs(H_ref_f(:, 1:cutoff_bin, :));
        E_ref = sum(H_ref_low(:).^2);
        
        E_compass = sum(abs(H_test_compass(:, 1:cutoff_bin, :)).^2, 'all');
        alpha_compass = sqrt(E_ref / E_compass);
        H_test_compass = H_test_compass * alpha_compass;
        
        E_bsm = sum(abs(H_test_bsm(:, 1:cutoff_bin, :)).^2, 'all');
        alpha_bsm = sqrt(E_ref / E_bsm);
        H_test_bsm = H_test_bsm * alpha_bsm;
        
        fprintf('   -> Norm Gain   | COMPASS: %+.2f dB | Std BSM: %+.2f dB\n', ...
                20*log10(alpha_compass), 20*log10(alpha_bsm));
                
        H_test_compass = (1 - hf_mix_3D) .* H_test_compass + hf_mix_3D .* H_ref_f;
        H_test_bsm     = (1 - hf_mix_3D) .* H_test_bsm     + hf_mix_3D .* H_ref_f;
        
        H_test_compass(:, 1, :) = real(H_test_compass(:, 1, :));
        H_test_bsm(:, 1, :)     = real(H_test_bsm(:, 1, :));

        % -----------------------------------------------------------------
        % CALCULATE FULL METRICS (NMSE, MagErr, LME, BSD)
        % -----------------------------------------------------------------
        den_nmse = mean(abs(H_ref_f).^2, 1); % Power of reference
        
        % NMSE
        num_nmse_comp = mean(abs(H_ref_f - H_test_compass).^2, 1);
        results.COMPASS.(method_name).(cond).NMSE = squeeze(mean(10*log10(num_nmse_comp ./ den_nmse), 3));
        
        num_nmse_bsm = mean(abs(H_ref_f - H_test_bsm).^2, 1);
        results.BSM.(method_name).(cond).NMSE = squeeze(mean(10*log10(num_nmse_bsm ./ den_nmse), 3));
        
        % MagErr
        num_mag_comp = mean((abs(H_ref_f) - abs(H_test_compass)).^2, 1);
        results.COMPASS.(method_name).(cond).MagErr = squeeze(mean(10*log10(num_mag_comp ./ den_nmse), 3));
        
        num_mag_bsm = mean((abs(H_ref_f) - abs(H_test_bsm)).^2, 1);
        results.BSM.(method_name).(cond).MagErr = squeeze(mean(10*log10(num_mag_bsm ./ den_nmse), 3));
        
        % LME (Mean of 20*log10(Ref/Test) across directions, averaged across ears)
        results.COMPASS.(method_name).(cond).LME = squeeze(mean(mean( 20*log10(abs(H_ref_f) ./ (abs(H_test_compass)+1e-12)), 1), 3));
        results.BSM.(method_name).(cond).LME    = squeeze(mean(mean( 20*log10(abs(H_ref_f) ./ (abs(H_test_bsm)+1e-12)), 1), 3));

        % BSD
        [bsd_raw_compass, f_c_bsd] = get_gammatone(H_ref_f, H_test_compass, f_band_bsd, fs, ERBstruct);
        [bsd_raw_bsm, ~]           = get_gammatone(H_ref_f, H_test_bsm, f_band_bsd, fs, ERBstruct);
        
        results.COMPASS.(method_name).(cond).bsd_L = squeeze(bsd_raw_compass(:, :, 1)).'; 
        results.COMPASS.(method_name).(cond).bsd_R = squeeze(bsd_raw_compass(:, :, 2)).';
        
        results.BSM.(method_name).(cond).bsd_L = squeeze(bsd_raw_bsm(:, :, 1)).';
        results.BSM.(method_name).(cond).bsd_R = squeeze(bsd_raw_bsm(:, :, 2)).';

        % -----------------------------------------------------------------
        % CONVERT TO TIME DOMAIN
        % -----------------------------------------------------------------
        H_full_compass = zeros(Q_dirs, nFFT, 2);
        H_full_bsm     = zeros(Q_dirs, nFFT, 2);
        
        H_full_compass(:, 1:nFFT/2+1, :) = H_test_compass;
        H_full_bsm(:, 1:nFFT/2+1, :)     = H_test_bsm;
        
        H_full_compass(:, nFFT/2+2:end, :) = conj(flip(H_test_compass(:, 2:nFFT/2, :), 2));
        H_full_bsm(:, nFFT/2+2:end, :)     = conj(flip(H_test_bsm(:, 2:nFFT/2, :), 2));
        
        results.COMPASS.(method_name).(cond).bir = real(ifft(H_full_compass, nFFT, 2));
        results.BSM.(method_name).(cond).bir     = real(ifft(H_full_bsm, nFFT, 2));
    end
end

% --- 6. Save Data ---
H_ref_f(:, 1, :) = real(H_ref_f(:, 1, :));

H_ref_full = zeros(Q_dirs, nFFT, 2);
H_ref_full(:, 1:nFFT/2+1, :) = H_ref_f;
H_ref_full(:, nFFT/2+2:end, :) = conj(flip(H_ref_f(:, 2:nFFT/2, :), 2));

bir_ref = real(ifft(H_ref_full, nFFT, 2));

save_name = 'binaural_bsd_evaluation.mat';
fprintf('\nSaving comprehensive results to %s...\n', save_name);
save(save_name, 'results', 'bir_ref', 'fs', 'f_c_bsd', 'az_deg', 'el_deg', '-v7.3');

% =========================================================================
% --- 7. PLOTTING A SPECIFIC CONDITION ---
% =========================================================================
fprintf('Generating Plots for Condition: %s\n', condition_to_plot);

methods_to_plot = fieldnames(results.COMPASS);
num_methods = length(methods_to_plot);

% 1. Spatial Maps (BSD Left Ear only for brevity)
[AZ_grid, EL_grid] = meshgrid(linspace(-180, 180, 360), linspace(-90, 90, 180));
fig_map = figure('Name', sprintf('Spatial Maps (%s) - Left Ear', condition_to_plot), ...
             'Color', 'w', 'Position', [50, 100, 450 * num_methods, 700]);
t_map = tiledlayout(2, num_methods, 'Padding', 'compact', 'TileSpacing', 'compact');
c_limits = [0, 5];

for m = 1:num_methods
    method_name = methods_to_plot{m};
    if ~isfield(results.COMPASS.(method_name), condition_to_plot), continue; end
    
    mean_compass = mean(results.COMPASS.(method_name).(condition_to_plot).bsd_L, 2);
    mean_bsm     = mean(results.BSM.(method_name).(condition_to_plot).bsd_L, 2);
    
    figure(fig_map); nexttile(m);
    contourf(AZ_grid, EL_grid, griddata(az_deg, el_deg, mean_compass, AZ_grid, EL_grid, 'natural'), 100, 'LineColor', 'none');
    colormap('turbo'); clim(c_limits); grid on; set(gca, 'Layer', 'top');
    xticks([-180, -90, 0, 90, 180]); yticks([-90, 0, 90]);
    title(sprintf('COMPASS-BSM\n%s', strrep(method_name, '_', '\_')), 'FontSize', 12);
    if m == 1, ylabel('Elevation (Deg)', 'FontWeight', 'bold'); else, yticklabels({}); end
    xticklabels({});
    
    figure(fig_map); nexttile(m + num_methods);
    contourf(AZ_grid, EL_grid, griddata(az_deg, el_deg, mean_bsm, AZ_grid, EL_grid, 'natural'), 100, 'LineColor', 'none');
    colormap('turbo'); clim(c_limits); grid on; set(gca, 'Layer', 'top');
    xticks([-180, -90, 0, 90, 180]); yticks([-90, 0, 90]);
    if m == 1, ylabel('Elevation (Deg)', 'FontWeight', 'bold'); else, yticklabels({}); end
    xlabel('Azimuth (Degrees)', 'FontWeight', 'bold');
    title(sprintf('Standard BSM\n%s', strrep(method_name, '_', '\_')), 'FontSize', 12);
end
cb1 = colorbar; cb1.Layout.Tile = 'east'; cb1.Label.String = 'Mean BSD (dB)';
sgtitle(sprintf('Spatial BSD Distribution - Condition: %s [Left Ear]', condition_to_plot), 'FontSize', 16, 'FontWeight', 'bold');

% 2. 4-Panel Metric Curves (Matches original format)
for m = 1:num_methods
    method_name = methods_to_plot{m};
    if ~isfield(results.COMPASS.(method_name), condition_to_plot), continue; end
    
    fig_metrics = figure('Name', sprintf('Metrics (%s) - %s', condition_to_plot, method_name), ...
                 'Color', 'w', 'Position', [100 + m*50, 400, 1200, 350]);
    t_metrics = tiledlayout(1, 4, 'Padding', 'compact', 'TileSpacing', 'compact');
    
    % Data Extraction
    lme_com = results.COMPASS.(method_name).(condition_to_plot).LME;
    lme_bsm = results.BSM.(method_name).(condition_to_plot).LME;
    
    nmse_com = results.COMPASS.(method_name).(condition_to_plot).NMSE;
    nmse_bsm = results.BSM.(method_name).(condition_to_plot).NMSE;
    
    mag_com = results.COMPASS.(method_name).(condition_to_plot).MagErr;
    mag_bsm = results.BSM.(method_name).(condition_to_plot).MagErr;
    
    bsd_com = mean(results.COMPASS.(method_name).(condition_to_plot).bsd_L, 1);
    bsd_bsm = mean(results.BSM.(method_name).(condition_to_plot).bsd_L, 1);
    
    % Plot LME
    nexttile(1); hold on; grid on;
    plot(f_axis(1:end), lme_bsm, '-', 'Color', [0 0.4470 0.7410], 'LineWidth', 2, 'DisplayName', 'Std BSM');
    plot(f_axis(1:end), lme_com, '-', 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 2, 'DisplayName', 'COMPASS');
    set(gca, 'XScale', 'log'); xlim([100, fs/2]); ylim([0, 20]);
    xlabel('Frequency (Hz)', 'FontWeight', 'bold'); ylabel('Error (dB)', 'FontWeight', 'bold');
    title('LME (Konstantin)', 'FontSize', 12); legend('Location', 'northwest', 'FontSize', 9);
    
    % Plot NMSE
    nexttile(2); hold on; grid on;
    plot(f_axis(1:end), nmse_bsm, '-', 'Color', [0 0.4470 0.7410], 'LineWidth', 2);
    plot(f_axis(1:end), nmse_com, '-', 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 2);
    set(gca, 'XScale', 'log'); xlim([100, fs/2]); ylim([-25, 15]);
    xlabel('Frequency (Hz)', 'FontWeight', 'bold'); ylabel('Error (dB)', 'FontWeight', 'bold');
    title('NMSE', 'FontSize', 12);
    
    % Plot Magnitude Error
    nexttile(3); hold on; grid on;
    plot(f_axis(1:end), mag_bsm, '-', 'Color', [0 0.4470 0.7410], 'LineWidth', 2);
    plot(f_axis(1:end), mag_com, '-', 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 2);
    set(gca, 'XScale', 'log'); xlim([100, fs/2]); ylim([-25, 15]);
    xlabel('Frequency (Hz)', 'FontWeight', 'bold'); ylabel('Error (dB)', 'FontWeight', 'bold');
    title('Magnitude Error', 'FontSize', 12);
    
    % Plot BSD
    nexttile(4); hold on; grid on;
    plot(f_c_bsd, bsd_bsm, '-', 'Color', [0 0.4470 0.7410], 'LineWidth', 2);
    plot(f_c_bsd, bsd_com, '-', 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 2);
    set(gca, 'XScale', 'log'); xlim([20, f_band_bsd(2)]); ylim([0, 3.5]);
    xlabel('Frequency (Hz)', 'FontWeight', 'bold'); ylabel('Error (dB)', 'FontWeight', 'bold');
    title('BSD', 'FontSize', 12);
    
    sgtitle(sprintf('%s Metrics (Condition: %s)', strrep(method_name, '_', '\_'), condition_to_plot), 'FontSize', 16, 'FontWeight', 'bold');
end

% =========================================================================
% --- 8. AURALIZATIONS (Best, Average, Worst Directions) ---
% =========================================================================
fprintf('\nGenerating Auralizations for Condition: %s\n', condition_to_plot);

if ~isempty(methods_to_plot)
    method_to_auralize = methods_to_plot{1}; 
    
    % Average BSD across Left and Right ear to find global spatial extrema
    mean_bsd_per_dir = mean(results.COMPASS.(method_to_auralize).(condition_to_plot).bsd_L + ...
                            results.COMPASS.(method_to_auralize).(condition_to_plot).bsd_R, 2) / 2;

    [~, best_idx]  = min(mean_bsd_per_dir);
    [~, worst_idx] = max(mean_bsd_per_dir);
    [~, avg_idx]   = min(abs(mean_bsd_per_dir - median(mean_bsd_per_dir)));

    target_dirs = [best_idx, avg_idx, worst_idx];
    dir_labels  = {'Best', 'Average', 'Worst'};

    % Attempt to load a dry speech file, fallback to synthesized audio
    try
        [dry_sig, fs_dry] = audioread('female_speech.wav');
        if fs_dry ~= fs, dry_sig = resample(dry_sig, fs, fs_dry); end
        dry_sig = dry_sig(:,1); % Force mono
    catch
        fprintf('   -> "dry_speech.wav" not found. Generating a 3-second synthesized source...\n');
        % Generate filtered noise bursts as a testing source
        dry_sig = randn(fs * 3, 1);
        [b, a] = butter(2, [300 3000]/(fs/2)); 
        dry_sig = filter(b, a, dry_sig);
        dry_sig = dry_sig .* (sin(2*pi*2*(0:length(dry_sig)-1)'/fs) > 0); % Modulate with 2Hz tremolo
        dry_sig = dry_sig / max(abs(dry_sig));
    end

    out_dir = fullfile(pwd, 'Auralizations');
    if ~exist(out_dir, 'dir'), mkdir(out_dir); end

    for i = 1:3
        idx = target_dirs(i);
        lbl = dir_labels{i};
        
        fprintf('   -> Exporting %s Direction (Az: %.1f, El: %.1f)...\n', lbl, az_deg(idx), el_deg(idx));
        
        % Extract BIRs for this specific direction
        bir_ref_dir = squeeze(bir_ref(idx, :, :));
        bir_com_dir = squeeze(results.COMPASS.(method_to_auralize).(condition_to_plot).bir(idx, :, :));
        bir_bsm_dir = squeeze(results.BSM.(method_to_auralize).(condition_to_plot).bir(idx, :, :));
        
        % Convolve with dry signal
        out_ref = [conv(dry_sig, bir_ref_dir(:,1)), conv(dry_sig, bir_ref_dir(:,2))];
        out_com = [conv(dry_sig, bir_com_dir(:,1)), conv(dry_sig, bir_com_dir(:,2))];
        out_bsm = [conv(dry_sig, bir_bsm_dir(:,1)), conv(dry_sig, bir_bsm_dir(:,2))];
        
        % Normalize to avoid clipping
        max_val = max([abs(out_ref(:)); abs(out_com(:)); abs(out_bsm(:))]);
        out_ref = out_ref / max_val * 0.9;
        out_com = out_com / max_val * 0.9;
        out_bsm = out_bsm / max_val * 0.9;
        
        % Save to WAV
        audiowrite(fullfile(out_dir, sprintf('%s_Dir_REF.wav', lbl)), out_ref, fs);
        audiowrite(fullfile(out_dir, sprintf('%s_Dir_COMPASS.wav', lbl)), out_com, fs);
        audiowrite(fullfile(out_dir, sprintf('%s_Dir_BSM.wav', lbl)), out_bsm, fs);
    end
end

fprintf('\nEvaluation Complete!\n');