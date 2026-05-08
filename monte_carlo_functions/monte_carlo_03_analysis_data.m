function monte_carlo_03_analysis_data(base_path, results_dir, results_txt_file, condition_name, plot_flag, fs_proc)

    conf.fs_proc = fs_proc;
    conf.f_low_limit  = 20;
    conf.f_high_limit = conf.fs_proc/2;
    ERBstruct = create_erb_struct(conf.fs_proc, [conf.f_low_limit, conf.f_high_limit], 32);

    file_list = dir(fullfile(results_dir, 'eval_scene_*.mat'));
    N_files = length(file_list);
    if N_files == 0, return; end

    % Scan first file to get all algorithm names
    temp = load(fullfile(file_list(1).folder, file_list(1).name), 'eval_data');
    algos = fieldnames(temp.eval_data.BinauralSignals);
    algos(strcmp(algos, 'Reference')) = [];
    
    % Group algorithms by Grid Condition (Exclude True_Measured)
    grid_conditions = {};
    for a = 1:length(algos)
        if contains(algos{a}, 'True_Measured')
            continue; 
        end
        parts = strsplit(algos{a}, '_');
        grid_cond = parts{end}; 
        if ~ismember(grid_cond, grid_conditions)
            grid_conditions{end+1} = grid_cond;
        end
    end

    freq_data = struct();

    for i = 1:N_files
        fname = fullfile(file_list(i).folder, file_list(i).name);
        data = load(fname, 'eval_data').eval_data;
        
        ref_binaural = data.BinauralSignals.Reference; 
        
        % Compute Binaural Reference Metrics
        [bms_ref, ild_ref, ic_ref, f_erb_binaural] = compute_binaural_metrics(ref_binaural, fs_proc, conf);
        
        for a = 1:length(algos)
            algo = algos{a};
            test_binaural = data.BinauralSignals.(algo); 
            
            % Process Left and Right Ears
            [aligned_L, ~] = align_and_scale(ref_binaural(:,1), test_binaural(:,1));
            [~, mf_L] = calculate_all_metrics(ref_binaural(:,1), aligned_L, fs_proc, conf, ERBstruct);
            stoi_L = stoi(aligned_L, ref_binaural(:,1), fs_proc);
            
            [aligned_R, ~] = align_and_scale(ref_binaural(:,2), test_binaural(:,2));
            [~, mf_R] = calculate_all_metrics(ref_binaural(:,2), aligned_R, fs_proc, conf, ERBstruct);
            stoi_R = stoi(aligned_R, ref_binaural(:,2), fs_proc);
            
            % Compute Binaural Test Metrics
            [bms_test, ild_test, ic_test, ~] = compute_binaural_metrics(test_binaural, fs_proc, conf);
            
            if ~isfield(freq_data, 'axes')
                freq_data.axes.f_axis = mf_L.f_axis; 
                freq_data.axes.f_erb  = ERBstruct.f_c;
                freq_data.axes.f_erb_binaural = f_erb_binaural;
            end
            
            % Accumulate averages across ears
            if ~isfield(freq_data, 'Average'), freq_data.Average = struct(); end
            if ~isfield(freq_data.Average, algo)
                freq_data.Average.(algo).stft_nmse = [];
                freq_data.Average.(algo).mag_err = [];
                freq_data.Average.(algo).bsd = [];
                freq_data.Average.(algo).bms_sq = [];
                freq_data.Average.(algo).ild_sq = [];
                freq_data.Average.(algo).ic_sq = [];
                freq_data.Scalars.(algo).stoi = [];
            end
            
            freq_data.Average.(algo).stft_nmse(:, end+1) = (mf_L.nmse + mf_R.nmse) / 2;
            freq_data.Average.(algo).mag_err(:, end+1)   = (mf_L.mag_err + mf_R.mag_err) / 2;
            freq_data.Average.(algo).bsd(:, end+1)       = (mf_L.bsd + mf_R.bsd) / 2;
            freq_data.Average.(algo).bms_sq(:, end+1)    = (bms_ref - bms_test).^2;
            freq_data.Average.(algo).ild_sq(:, end+1)    = (ild_ref - ild_test).^2;
            freq_data.Average.(algo).ic_sq(:, end+1)     = (ic_ref - ic_test).^2;
            freq_data.Scalars.(algo).stoi(end+1)         = (stoi_L + stoi_R) / 2;
        end
    end

    if plot_flag
        [out_dir, ~, ~] = fileparts(results_txt_file);
        
        % Generate figures per Grid Condition
        for g = 1:length(grid_conditions)
            grid_cond = grid_conditions{g};
            plot_grid_results(freq_data, grid_cond, algos, condition_name, out_dir);
        end
    end
end

function plot_grid_results(freq_data, grid_cond, all_algos, condition_name, out_dir)
    % Find algorithms for this specific grid
    grid_algos = all_algos(endsWith(all_algos, ['_' grid_cond]));
    
    % Append the Baseline (True Measured)
    if isfield(freq_data.Average, 'BSM_True_Measured')
        grid_algos = [grid_algos; {'BSM_True_Measured'; 'COMPASS_True_Measured'}];
    end
    
    % --- FIGURE 1: SPECTRAL METRICS & STOI ---
    fig1 = figure('Name', sprintf('Metrics: %s - %s', condition_name, grid_cond), ...
                 'Position', [100, 100, 1400, 800], 'Color', 'w');
                 
    metrics = {'stft_nmse', 'mag_err', 'bsd'};
    titles = {'NMSE', 'Magnitude Error', 'Basic Spectral Distance'};
    y_labels = {'NMSE (dB)', 'Mag Error (dB)', 'BSD'};
    y_limits = {[-40 5], [-40 5], [0 15]}; 
    
    c_map = lines(3); % Red, Blue, Green
    
    for m = 1:3
        subplot(2, 2, m); hold on; grid on;
        
        if strcmp(metrics{m}, 'bsd'), x_axis = freq_data.axes.f_erb(:);
        else, x_axis = freq_data.axes.f_axis(:); end
        
        for a = 1:length(grid_algos)
            algo = grid_algos{a};
            
            % Assign Colors & Line Widths
            lw = 2;
            if contains(algo, 'OBTA'), c = c_map(1,:); 
            elseif contains(algo, 'SUp'), c = c_map(2,:); 
            elseif contains(algo, 'TIK'), c = c_map(3,:);
            elseif contains(algo, 'True_Measured'), c = [0.3 0.3 0.3]; 
            else, c = [0.5 0.5 0.5]; end
            
            % Assign Line Styles
            if contains(algo, 'BSM_'), ls = '--'; 
            else, ls = '-'; end 
            
            % Clean Legend Name
            if contains(algo, 'True_Measured')
                disp_name = strrep(algo, '_True_Measured', ' (True Grid)');
            else
                disp_name = strrep(strrep(algo, ['_' grid_cond], ''), '_', ' ');
            end
            
            data_matrix = freq_data.Average.(algo).(metrics{m});
            mu_plot = mean(data_matrix, 2);
            plot(x_axis, mu_plot, 'Color', c, 'LineStyle', ls, 'LineWidth', lw, 'DisplayName', disp_name);
        end
        
        set(gca, 'XScale', 'log'); 
        xlim([20 8000]); ylim(y_limits{m});
        xlabel('Frequency (Hz)'); ylabel(y_labels{m}); title(titles{m});
        
        if m == 1, legend('Location', 'best', 'NumColumns', 2); end 
    end
    
    % --- STOI Bar Chart ---
    subplot(2, 2, 4); hold on; grid on;
    stoi_means = zeros(1, length(grid_algos));
    for a = 1:length(grid_algos)
        algo = grid_algos{a};
        stoi_means(a) = mean(freq_data.Scalars.(algo).stoi(~isnan(freq_data.Scalars.(algo).stoi)));
        
        if contains(algo, 'OBTA'), c = c_map(1,:); 
        elseif contains(algo, 'SUp'), c = c_map(2,:); 
        elseif contains(algo, 'TIK'), c = c_map(3,:);
        elseif contains(algo, 'True_Measured'), c = [0.3 0.3 0.3]; 
        else, c = [0.5 0.5 0.5]; end
        
        if contains(algo, 'BSM_'), hatch = 0.5; else, hatch = 1; end
        
        bar(a, stoi_means(a), 'FaceColor', c, 'FaceAlpha', hatch, 'EdgeColor', 'k');
    end
    
    clean_names = {};
    for a = 1:length(grid_algos)
        if contains(grid_algos{a}, 'True_Measured')
            clean_names{end+1} = strrep(grid_algos{a}, '_True_Measured', ' (True)');
        else
            clean_names{end+1} = strrep(strrep(grid_algos{a}, ['_' grid_cond], ''), '_', ' ');
        end
    end
    
    set(gca, 'XTick', 1:length(grid_algos), 'XTickLabel', clean_names, 'XTickLabelRotation', 45);
    ylabel('STOI Score'); ylim([0 1.1]); title('Speech Intelligibility (STOI)');
    
    sgtitle(sprintf('Binaural Evaluation | Cond: %s | Grid: %s', strrep(condition_name, '_', '\_'), strrep(grid_cond, '_', '\_')));
    
    % Save Fig 1
    saveas(fig1, fullfile(out_dir, sprintf('%s_%s_Metrics.png', condition_name, grid_cond)));
    
    % % --- FIGURE 2: BINAURAL METRICS (BMS, ILD, IC) ---
    % fig2 = figure('Name', sprintf('Binaural Metrics: %s - %s', condition_name, grid_cond), ...
    %              'Position', [150, 150, 1400, 400], 'Color', 'w');
    % 
    % bin_metrics = {'bms_sq', 'ild_sq', 'ic_sq'};
    % bin_titles = {'BMS RMSE', 'ILD RMSE', 'IC RMSE'};
    % bin_y_labels = {'RMSE (dB)', 'RMSE (dB)', 'RMSE'};
    % 
    % for m = 1:3
    %     subplot(1, 3, m); hold on; grid on;
    % 
    %     for a = 1:length(grid_algos)
    %         algo = grid_algos{a};
    % 
    %         % Assign Colors & Line Widths (Same as Fig 1)
    %         lw = 2;
    %         if contains(algo, 'OBTA'), c = c_map(1,:); 
    %         elseif contains(algo, 'SUp'), c = c_map(2,:); 
    %         elseif contains(algo, 'TIK'), c = c_map(3,:);
    %         elseif contains(algo, 'True_Measured'), c = [0.3 0.3 0.3]; 
    %         else, c = [0.5 0.5 0.5]; end
    % 
    %         % Assign Line Styles
    %         if contains(algo, 'BSM_'), ls = '--'; 
    %         else, ls = '-'; end 
    % 
    %         % Clean Legend Name
    %         if contains(algo, 'True_Measured')
    %             disp_name = strrep(algo, '_True_Measured', ' (True Grid)');
    %         else
    %             disp_name = strrep(strrep(algo, ['_' grid_cond], ''), '_', ' ');
    %         end
    % 
    %         data_matrix_sq = freq_data.Average.(algo).(bin_metrics{m});
    %         rmse_plot = sqrt(mean(data_matrix_sq, 2)); % RMSE across Monte Carlo iterations
    %         plot(freq_data.axes.f_erb_binaural, rmse_plot, 'Color', c, 'LineStyle', ls, 'LineWidth', lw, 'DisplayName', disp_name);
    %     end
    % 
    %     set(gca, 'XScale', 'log'); 
    %     xlim([20 8000]); 
    %     xlabel('Frequency (Hz)'); ylabel(bin_y_labels{m}); title(bin_titles{m});
    % 
    %     if m == 1, legend('Location', 'best', 'NumColumns', 1); end 
    % end
    % 
    % sgtitle(sprintf('Binaural Covariance Errors | Cond: %s | Grid: %s', strrep(condition_name, '_', '\_'), strrep(grid_cond, '_', '\_')));
    % 
    % % Save Fig 2
    % saveas(fig2, fullfile(out_dir, sprintf('%s_%s_Binaural_Metrics.png', condition_name, grid_cond)));
end

% --- HELPER FUNCTIONS ---
function [aligned_test, alpha] = align_and_scale(ref, test)
    L_ref = length(ref); L_test = length(test);
    if L_test > L_ref, test = test(1:L_ref); elseif L_test < L_ref, test = [test; zeros(L_ref - L_test, 1)]; end
    [c, lags] = xcorr(ref, test); [~, I] = max(abs(c)); delay = lags(I);
    aligned_test = circshift(test, delay);
    alpha = sum(aligned_test .* ref) / (sum(aligned_test.^2) + 1e-12);
    aligned_test = aligned_test * alpha;
    
end

function [out, out_f] = calculate_all_metrics(sig_ref, sig_test, fs, conf, ERBstruct)
    win_size = 512; overlap = win_size / 2; nfft = 512; window = hann(win_size); 
    [S_ref, f_axis, ~] = spectrogram(sig_ref, window, overlap, nfft, fs);
    [S_test, ~, ~] = spectrogram(sig_test, window, overlap, nfft, fs);
    idx_eval = find(f_axis >= conf.f_low_limit & f_axis <= conf.f_high_limit);
    out_f.f_axis = f_axis(idx_eval);
    ref_sq = abs(S_ref(idx_eval, :)).^2; err_sq = abs(S_ref(idx_eval, :) - S_test(idx_eval, :)).^2;
    act = sum(ref_sq, 1) > 1e-12;
    if any(act)
        nmse_f = mean(err_sq(:, act), 2) ./ (mean(ref_sq(:, act), 2) + 1e-12);
        out_f.nmse = 10 * log10(nmse_f + 1e-12); out.nmse = mean(out_f.nmse);
        mag_err_f = mean(abs(abs(S_ref(idx_eval,act)) - abs(S_test(idx_eval,act))), 2) ./ (mean(abs(S_ref(idx_eval,act)), 2) + 1e-12);
        out_f.mag_err = 20 * log10(mag_err_f + 1e-12); out.mag_err = mean(out_f.mag_err);
        out_f.bsd = BSD_ERB_fast(sig_ref, sig_test, ERBstruct); out.bsd = mean(out_f.bsd);
    else
        out_f.nmse = zeros(length(idx_eval), 1); out_f.mag_err = zeros(length(idx_eval), 1); out_f.bsd = zeros(ERBstruct.n, 1);
    end
end

function ERBstruct = create_erb_struct(fs, f_lim, n_bands)
    ERBstruct.fs = fs; ERBstruct.n = n_bands;
    low_erb = 21.4 * log10(4.37 * f_lim(1) / 1000 + 1); high_erb = 21.4 * log10(4.37 * f_lim(2) / 1000 + 1);
    erb_val = linspace(low_erb, high_erb, n_bands)'; f_c = (10.^(erb_val / 21.4) - 1) / 4.37 * 1000;
    ERBstruct.f_c = f_c; T = 1/fs; t = (0:round(0.1*fs)-1)' * T; C = zeros(length(t), n_bands);
    for k = 1:n_bands, fc = f_c(k); b = 1.019 * 24.7 * (4.37 * fc / 1000 + 1); ir = t.^3 .* exp(-2*pi*b*t) .* cos(2*pi*fc*t); C(:,k) = ir / max(abs(fft(ir))); end
    ERBstruct.C = C;
end

function BSD = BSD_ERB_fast(x_ref, x_test, ERBstruct)
    len = max(size(x_ref,1), size(x_test,1));
    X_ref = fft([x_ref; zeros(len-size(x_ref,1),1)]); X_test = fft([x_test; zeros(len-size(x_test,1),1)]);
    BSD = zeros(ERBstruct.n, 1);
    for k = 1:ERBstruct.n
        Hk = abs(fft(ERBstruct.C(:,k), len));
        BSD(k) = abs(10*log10( sum((Hk .* abs(X_test)).^2) / (sum((Hk .* abs(X_ref)).^2) + 1e-12) ));
    end
end

function [BMS_erb, ILD_erb, IC_erb, f_erb] = compute_binaural_metrics(p_t, fs, conf)
    % Extracts BMS, ILD, and IC from a binaural signal [N_samples x 2]
    % using 512 samples with no overlap.
    
    win_size = 512;
    overlap = 0;
    nfft = 512;
    
    % Left and Right channel spectrograms (using Rectangular window for no overlap)
    [S_L, F, ~] = spectrogram(p_t(:, 1), rectwin(win_size), overlap, nfft, fs);
    [S_R, ~, ~] = spectrogram(p_t(:, 2), rectwin(win_size), overlap, nfft, fs);
    
    % Expected values (mean across time frames) -> Eq 33
    c_ll = mean(abs(S_L).^2, 2);
    c_rr = mean(abs(S_R).^2, 2);
    c_lr = mean(S_L .* conj(S_R), 2);
    
    % Compute metrics per frequency bin -> Eq 34, 35, 36
    BMS_f = 10 * log10(c_ll + c_rr + 1e-12);
    ILD_f = 10 * log10((c_ll + 1e-12) ./ (c_rr + 1e-12));
    IC_f  = real(c_lr) ./ (sqrt(c_ll .* c_rr) + 1e-12);
    
    % Average over ERB scale 
    erb_scale = 21.4 * log10(4.37 * F / 1000 + 1);
    
    % Define ERB band edges based on conf limits
    num_erb_bands = 32; 
    f_min_erb = 21.4 * log10(4.37 * conf.f_low_limit / 1000 + 1);
    f_max_erb = 21.4 * log10(4.37 * conf.f_high_limit / 1000 + 1);
    erb_edges = linspace(f_min_erb, f_max_erb, num_erb_bands + 1);
    
    BMS_erb = zeros(num_erb_bands, 1);
    ILD_erb = zeros(num_erb_bands, 1);
    IC_erb  = zeros(num_erb_bands, 1);
    f_erb   = zeros(num_erb_bands, 1); 
    
    for b = 1:num_erb_bands
        % Find STFT bins that fall into the current ERB band
        idx = find(erb_scale >= erb_edges(b) & erb_scale < erb_edges(b+1));
        
        if isempty(idx)
            continue; 
        end
        
        % Average the metric values within this ERB band
        BMS_erb(b) = mean(BMS_f(idx));
        ILD_erb(b) = mean(ILD_f(idx));
        IC_erb(b)  = mean(IC_f(idx));
        f_erb(b)   = (10^((erb_edges(b) + erb_edges(b+1))/2 / 21.4) - 1) / 4.37 * 1000;
    end
end

function metrics = compute_binaural_errors(BMS_ref, ILD_ref, IC_ref, BMS_test, ILD_test, IC_test)
    % Computes RMSE and biases across frequency bands
    valid_idx = BMS_ref ~= 0; 
    N_f = sum(valid_idx);
    
    if N_f == 0
        metrics.bms_rmse = NaN;
        metrics.ild_rmse = NaN;
        metrics.ic_rmse  = NaN;
        metrics.ic_bias  = NaN;
        return;
    end
    
    metrics.bms_rmse = sqrt((1/N_f) * sum((BMS_ref(valid_idx) - BMS_test(valid_idx)).^2));
    metrics.ild_rmse = sqrt((1/N_f) * sum((ILD_ref(valid_idx) - ILD_test(valid_idx)).^2));
    metrics.ic_rmse  = sqrt((1/N_f) * sum((IC_ref(valid_idx) - IC_test(valid_idx)).^2));
    
    % Delta IC Bias: IC_test - IC_ref
    % Positive bias = test is too coherent (lacking envelopment)
    metrics.ic_bias = (1/N_f) * sum(IC_test(valid_idx) - IC_ref(valid_idx));
end