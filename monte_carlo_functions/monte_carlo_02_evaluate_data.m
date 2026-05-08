function monte_carlo_02_evaluate_data(base_path, data_dir, scenarios_file, results_dir, arraysetup, fs_proc, interp_methods)

    if ~exist(results_dir, 'dir'), mkdir(results_dir); end
    if ~isfile(scenarios_file), error('Scenarios file missing!'); end

    fprintf('\n=== STEP 1: Loading ARIA Array & ATF Data (All Methods) ===\n');
    
    dummy_params = init_params_local(base_path);
    dummy_params.fs = fs_proc;
    
    data_in = load_and_prepare_data_local(dummy_params, interp_methods); 
    data_in.HRTFpath = dummy_params.HRTFpath;
    data_in.ATFpath  = dummy_params.ATFpath;
    
    filt_len = data_in.nFFT / data_in.fs;
    BSMobj = setup_BSM_object(arraysetup.M, arraysetup.arrayType, 0, fs_proc, filt_len, 4, 36, 1.5e3, [15,60], data_in);
    W = eye(size([BSMobj.th_BSMgrid_vec, BSMobj.ph_BSMgrid_vec], 1));
    hobj_bsm = process_hrtf(BSMobj, data_in.HRTFpath, dummy_params.WignerDpath);

    fprintf('\n=== STEP 2: Source Extraction ===\n');
    load(scenarios_file, 'scenarioTable');
    N_total = height(scenarioTable);

    stft_params.nfft = 2^10;           
    stft_params.win_len = floor(stft_params.nfft / 2);     
    stft_params.win = [bartlett(stft_params.win_len); zeros(stft_params.nfft - stft_params.win_len, 1)]; 
    stft_params.hop = floor(stft_params.win_len / 2); 
    stft_params.fs  = fs_proc;

    lcmp_params.J = 8; 
    lcmp_params.beta = 1e-2; 
    lcmp_params.alpha = 0.95; 

    for i = 1:N_total
        scene_file = fullfile(data_dir, sprintf('scene_%04d.mat', i));
        if ~isfile(scene_file), continue; end
        temp = load(scene_file, 'scene_data');
        scene = temp.scene_data;
        row   = scenarioTable(i, :);
        
        fprintf('Processing Scene %d/%d... \n', i, N_total);
        if iscell(row.AudioFiles), target_paths = row.AudioFiles{1}; else, target_paths = row.AudioFiles; end
        
        max_samples = 5 * fs_proc;
        mic_signals_speech = zeros(max_samples, arraysetup.M);
        binaural_reference = zeros(max_samples, 2); 
        
        HRTF_direct = [];
        
        for t = 1:row.NumTargets
            if isfile(target_paths(t)), [dry_s, fs_s] = audioread(target_paths(t));
            else, dry_s = zeros(max_samples, 1); end
            
            if fs_s ~= fs_proc, dry_s = resample(dry_s, fs_proc, fs_s); end
            if length(dry_s) < max_samples, dry_s = [dry_s; zeros(max_samples - length(dry_s), 1)]; 
            else, dry_s = dry_s(1:max_samples, 1); end
            
            % Generate Mic Signals
            p_array_sig_curr = fftfilt(scene.Target_RIRs{t}.p_array_t, dry_s);
            mic_signals_speech = mic_signals_speech + p_array_sig_curr(1:max_samples, :);

            % HRTF Assignment
            [~, az_t, el_t] = calculate_doa(scene.arrayPos, row.TargetPositions{1}(t,:));
            idx_t = find_closest_doa(data_in.omega_atf(:,1:2), [el_t, az_t]);
            HRTF_direct = cat(3, HRTF_direct, squeeze(data_in.H_f(idx_t,:,:)).');
            
            % Generate TRUE Binaural Target Reference
            h_t = squeeze(data_in.hobj.data(idx_t, :, :));
            bin_L = fftfilt(h_t(:,1), dry_s);
            bin_R = fftfilt(h_t(:,2), dry_s);
            binaural_reference = binaural_reference + [bin_L(1:max_samples), bin_R(1:max_samples)];
        end

        eval_data = struct();
        eval_data.ID = i;
        eval_data.BinauralSignals.Reference = binaural_reference;
        
        % =================================================================
        % --- BASELINE: True Measured Dense Grid ---
        % =================================================================
        ATF_sources_ref = [];
        for t = 1:row.NumTargets
            [~, az_t, el_t] = calculate_doa(scene.arrayPos, row.TargetPositions{1}(t,:));
            idx_t = find_closest_doa(data_in.omega_atf(:,1:2), [el_t, az_t]);
            V_target = data_in.V_k_ref(:, idx_t, :);
            ATF_sources_ref = cat(3, ATF_sources_ref, permute(V_target, [1, 3, 2]));
        end
        
        c_ref = get_BSM_filters(BSMobj, hobj_bsm, data_in.V_k_ref, W);
        c_BSM_mls_ref = c_ref.f_mls; 
        
        bin_bsm_ref = apply_bsm_fft_domain(mic_signals_speech, c_BSM_mls_ref);
        
        [bin_compass_ref, ~, ~, ~] = compass_bsm_encoder_lcmp_adaptive_smoothed_fast(...
            mic_signals_speech, ATF_sources_ref, HRTF_direct, permute(c_BSM_mls_ref, [1, 3, 2]), stft_params, lcmp_params);
            
        eval_data.BinauralSignals.BSM_True_Measured = bin_bsm_ref(1:max_samples, :);
        eval_data.BinauralSignals.COMPASS_True_Measured = bin_compass_ref(1:max_samples, :);
        
        % =================================================================
        % --- Loop over all interpolation methods ---
        % =================================================================
        for m_idx = 1:length(interp_methods)
            method = interp_methods(m_idx);
            if ~isfield(data_in.V_k_interp, method), continue; end
            grids = fieldnames(data_in.V_k_interp.(method));
            
            for g_idx = 1:length(grids)
                grid_cond = grids{g_idx};
                
                ATF_sources = [];
                for t = 1:row.NumTargets
                    [~, az_t, el_t] = calculate_doa(scene.arrayPos, row.TargetPositions{1}(t,:));
                    idx_t = find_closest_doa(data_in.omega_atf(:,1:2), [el_t, az_t]);
                    V_target = data_in.V_k_interp.(method).(grid_cond)(:, idx_t, :);
                    ATF_sources = cat(3, ATF_sources, permute(V_target, [1, 3, 2]));
                end
                
                c_interp = get_BSM_filters(BSMobj, hobj_bsm, data_in.V_k_interp.(method).(grid_cond), W);
                c_BSM_mls = c_interp.f_mls; 
                
                bin_bsm = apply_bsm_fft_domain(mic_signals_speech, c_BSM_mls);
                % [bin_compass, ~, ~, ~] = compass_bsm_encoder_lcmp_adaptive_smoothed_fast(...
                %     mic_signals_speech, ATF_sources, HRTF_direct, permute(c_BSM_mls, [1, 3, 2]), stft_params, lcmp_params);
                
                [bin_compass, ~, ~, ~] = compass_bsm_encoder_anecoic(...
                    mic_signals_speech, ATF_sources, HRTF_direct, permute(c_BSM_mls, [1, 3, 2]), stft_params, lcmp_params);

                eval_data.BinauralSignals.(sprintf('BSM_%s_%s', method, grid_cond)) = bin_bsm(1:max_samples, :);
                eval_data.BinauralSignals.(sprintf('COMPASS_%s_%s', method, grid_cond)) = bin_compass(1:max_samples, :);
            end
        end
        
        save(fullfile(results_dir, sprintf('eval_scene_%04d.mat', i)), 'eval_data');
    end
end

% --- Full FFT-Domain BSM Mixer ---
function bin_out = apply_bsm_fft_domain(mic_sigs, c_BSM_freq)
    [N_samp, M_mics] = size(mic_sigs);
    [~, nBins, nEars] = size(c_BSM_freq);
    nFFT_filter = (nBins - 1) * 2;
    
    C_full = zeros(M_mics, nFFT_filter, nEars);
    C_full(:, 1:nBins, :) = c_BSM_freq;
    C_full(:, nBins+1:end, :) = conj(flip(c_BSM_freq(:, 2:end-1, :), 2));
    c_time = ifft(C_full, nFFT_filter, 2, 'symmetric'); 
    
    N_full = N_samp + nFFT_filter - 1;
    Mic_FFT = fft(mic_sigs, N_full, 1); 
    bin_out = zeros(N_full, nEars);
    
    for ear = 1:nEars
        for m = 1:M_mics
            H_m = conj(fft(c_time(m, :, ear).', N_full)); 
            bin_out(:, ear) = bin_out(:, ear) + ifft(Mic_FFT(:, m) .* H_m, 'symmetric');
        end
    end
    bin_out = bin_out(1:N_samp, :);
end

% --- Data Loader Helpers ---
function params = init_params_local(base_path)
    params.HRTFpath    = base_path + "/HRTF/HRIR_L2702_koln.sofa";
    params.ATFpath     = base_path + "/ATF/atfs_upsampled.mat";
    params.WignerDpath = base_path + "/third_party/WignerD/WignerDMatrix_diagN=32.mat";
end

function data = load_and_prepare_data_local(params, interp_methods)
    %startup_script(params.base);
    hobj = sofaToEaro(convertStringsToChars(params.HRTFpath));
    hobj.shutUp = true;
    if hobj.fs ~= params.fs, hobj = hobj.resampleData(params.fs); end
    
    ATF = load(params.ATFpath).atfs_upsampled;
    if ATF.fs ~= params.fs
        [p, q] = rat(params.fs / ATF.fs);
        
        if isfield(ATF.data, 'reference') && isfield(ATF.data.reference, 'atf')
            ATF.data.reference.atf = resample(ATF.data.reference.atf, p, q);
        end
        
        for m_idx = 1:length(interp_methods)
            method = interp_methods(m_idx);
            if isfield(ATF.data, method)
                conds = fieldnames(ATF.data.(method));
                for c_idx = 1:length(conds)
                    cond = conds{c_idx};
                    ATF.data.(method).(cond).atf = resample(ATF.data.(method).(cond).atf, p, q);
                end
            end
        end
    end

    omega_atf = [ATF.target_grid.theta.', ATF.target_grid.phi.', ones(size(ATF.target_grid.phi.'))];
    hobj = hobj.toSH(44,'SRC');
    hobj = hobj.toSpace('SRC', omega_atf(:,1), omega_atf(:,2));
    hobj.data = real(hobj.data);
    hobj.taps = 2^10; 
    
    tmp_ref = ATF.data.reference.atf;
    if size(tmp_ref,1) < hobj.taps, tmp_ref = [tmp_ref; zeros(hobj.taps - size(tmp_ref,1), size(tmp_ref,2), size(tmp_ref,3))]; end
    V_k_ref = fft(permute(tmp_ref, [3,2,1]), hobj.taps, 3);
    data.V_k_ref = V_k_ref(:,:,1:hobj.taps/2+1);
    
    for m_idx = 1:length(interp_methods)
        method = interp_methods(m_idx);
        if ~isfield(ATF.data, method), continue; end
        conds = fieldnames(ATF.data.(method));
        for i = 1:length(conds)
            cond = conds{i};
            tmp = ATF.data.(method).(cond).atf;
            if size(tmp,1) < hobj.taps, tmp = [tmp; zeros(hobj.taps - size(tmp,1), size(tmp,2), size(tmp,3))]; end
            V_k = fft(permute(tmp, [3,2,1]), hobj.taps, 3);
            data.V_k_interp.(method).(cond) = V_k(:,:,1:hobj.taps/2+1);
        end
    end

    H_k = fft(hobj.data, hobj.taps, 2);
    data.H_f = H_k(:, 1:hobj.taps/2+1, :);
    data.hobj = hobj;
    data.omega_atf = omega_atf;
    data.nFFT = hobj.taps;
    data.fs = params.fs;
end