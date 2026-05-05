function anechoic_analysis(arraysetup, base_path, save_folder_path, data_in, plot_flag, interp_method)
%ANECHOIC_ANALYSIS_FOV_BSM_V2 Main pipeline for BSM analysis
%   Fully Modular version dynamically handling arbitrary interpolation conditions

    if nargin < 4, data_in = []; end
    if nargin < 5, plot_flag = false; end
    if nargin < 6, interp_method = 'OBTA_NN'; end % Default to OBTA

    %% --- Parameters & Paths ---
    beta = 1;
    params = init_params(beta,arraysetup, base_path, save_folder_path);
    params.plot_figures = plot_flag; % OVERRIDE the internal true setting
    params.HRTFpath = data_in.HRTFpath;
    params.ATFpath = data_in.ATFpath;
    params.interp_method = interp_method; % Save the method

    %% --- Data Loading ---
    if isempty(data_in)
        data = load_and_prepare_data(params);
    else
        data = data_in;
        clear data_in
    end

    %% --- Setup BSM Objects ---
    [objs,data] = setup_BSM_objects(params, data);

    %% --- Compute Filters ---
    [coeffs,data] = compute_BSM_filters(objs, data, params);

    %% --- Estimate HRTFs ---
    hrtf_hat = estimate_hrtf(objs, coeffs, data, params);

    %% --- Evaluate Errors ---
    [errors,data] = evaluate_errors(hrtf_hat, data, objs, params);
    
    %% --- Plot Results ---
    if params.plot_figures
        mkdir(params.save);
        plot_results(errors, hrtf_hat, data, objs, params);
    end

    % %% --- Save Raw Un-Averaged Metrics for Partner ---
    % disp("Packaging raw, un-averaged metrics...")
    % raw_metrics = struct();
    % opts = {'mls'}; % Include both optimizations
    % 
    % % Dynamically assemble algorithm list: BSM + all interpolation conditions
    % algos = [{'bsm'}, data.interp_conditions(:)']; 
    % 
    % % Absolute ground truth (True HRTF)
    % y_abs = hrtf_hat.lebedev.ref;
    % 
    % 
    % 
    % for o = 1:numel(opts)
    %     opt = opts{o};
    % 
    %     % Relative ground truth (Dense Array BSM)
    %     y_rel = hrtf_hat.lebedev.(opt).bsm;
    % 
    %     for a = 1:numel(algos)
    %         algo = algos{a};
    %         x_leb = hrtf_hat.lebedev.(opt).(algo);
    % 
    %         % --- ABSOLUTE ERRORS (vs True HRTF) ---
    %         % Dimensions: [1674 directions x 257 frequency bins x 2 ears]
    %         raw_metrics.absolute.mag_err_dB.(opt).(algo) = 20 * log10(abs(x_leb) ./ (abs(y_abs) + 1e-12));
    %         raw_metrics.absolute.bsdr_dB.(opt).(algo)    = 10 * log10((abs(y_abs).^2 + 1e-12) ./ (abs(x_leb - y_abs).^2 + 1e-12));
    %         raw_metrics.absolute.sq_err.(opt).(algo)     = abs(x_leb - y_abs).^2;
    % 
    %         % --- RELATIVE ERRORS (vs Dense BSM) ---
    %         if ~strcmp(algo, 'bsm') % Skip BSM vs BSM
    %             raw_metrics.relative.mag_err_dB.(opt).(algo) = 20 * log10(abs(x_leb) ./ (abs(y_rel) + 1e-12));
    %             raw_metrics.relative.bsdr_dB.(opt).(algo)    = 10 * log10((abs(y_rel).^2 + 1e-12) ./ (abs(x_leb - y_rel).^2 + 1e-12));
    %             raw_metrics.relative.sq_err.(opt).(algo)     = abs(x_leb - y_rel).^2;
    %         end
    %     end
    % end
    % 
    % % Copy over the spatial cues (already un-averaged per direction)
    % raw_metrics.absolute.itd = errors.itd;
    % raw_metrics.absolute.ild = errors.ild;
    % raw_metrics.absolute.bsd = errors.bsd;
    % 
    % raw_metrics.relative.itd = errors.relative.itd;
    % raw_metrics.relative.ild = errors.relative.ild;
    % raw_metrics.relative.bsd = errors.relative.bsd;


    % Save raw binaural signals in time domain over the desnes grid

    disp("Packaging raw, un-averaged metrics...")
    opts = {'mls'}; % Include both optimizations
    
    % Dynamically assemble algorithm list: BSM + all interpolation conditions
    algos = [{'bsm'}, data.interp_conditions(:)']; 
    
    % Absolute ground truth (True HRTF)
    y_abs = hrtf_hat.lebedev.ref;
    binaural_sigs.true_ref = ifft(y_abs, data.nFFT, 2, "symmetric");

    

    
    for o = 1:numel(opts)
        opt = opts{o};
        
        % Relative ground truth (Dense Array BSM)
        y_rel = hrtf_hat.lebedev.(opt).bsm;

        
        binaural_sigs.rel_ref = ifft(y_rel, data.nFFT, 2, "symmetric");
        
        for a = 1:numel(algos)
            algo = algos{a};
            x_leb = hrtf_hat.lebedev.(opt).(algo);

            if ~strcmp(algo, 'bsm') % Skip BSM vs BSM
                binaural_sigs.(algo) = ifft(x_leb, data.nFFT, 2, "symmetric");
            end
        end
    end
    
    binaural_sigs.fs = data.fs;

    binaural_sigs.omega = data.omega_atf;

    binaural_sigs.ch_description = "[directions] x [time_sampels] x [left(1) / right(2)]";

    
    % Save to .mat file using -v7.3 to support large 3D matrices
    save_file_path = fullfile(params.save, sprintf('binaural_sigs_%s.mat', params.interp_method));
    save(save_file_path, 'binaural_sigs', '-v7.3');
    disp(['Saved binaural to: ', save_file_path]);

end % <--- End of main function

%% ===================== HELPER FUNCTIONS =====================

function [objs,data] = setup_BSM_objects(params, data)
%SETUP_BSM_OBJECTS Create BSM objects with different distributions

    filt_len = data.nFFT / data.fs;
    M = params.M;
    at = params.arrayType;
    az = params.head_rot_az;
    fs = data.fs;

    objs.BSM    = setup_BSM_object(M,at,az,fs,filt_len,4,36,params.f_cut_magLS,params.angles,data);
    objs.FoV    = setup_BSM_object(M,at,az,fs,filt_len,3,36,params.f_cut_magLS,params.angles,data);
    objs.BSM.beta = params.beta;

    data.omega_bsm        = [objs.BSM.th_BSMgrid_vec,objs.BSM.ph_BSMgrid_vec,ones(size(objs.BSM.ph_BSMgrid_vec))];
    data.omega_bsm_FoV    = [objs.FoV.th_BSMgrid_vec,objs.FoV.ph_BSMgrid_vec,ones(size(objs.FoV.ph_BSMgrid_vec))];

    % Calculate reference matrices
    tmp = data.ATF.data.reference.atf;
    tmp = permute(tmp,[3,2,1]);
    data.V_t_ref  = tmp;
    
    tmp = fft(data.V_t_ref,data.nFFT,3);
    tmp = tmp(:,:,1:end/2+1);
    data.V_k_ref  = tmp;

    % Horizontal plane extraction reference
    [~, loc] = ismember(data.omega_az, data.omega_bsm, 'rows');
    tmp = data.ATF.data.reference.atf(:,loc,:);
    tmp = permute(tmp,[3,2,1]);
    data.V_t_az_ref = tmp;

    tmp = fft(data.V_t_az_ref,data.nFFT,3);
    tmp = tmp(:,:,1:end/2+1);
    data.V_k_az_ref  = tmp;

    % Dynamic method selection
    method = params.interp_method; 
    
    % Fetch arbitrary sub-conditions dynamically
    conditions = fieldnames(data.ATF.data.(method));
    data.interp_conditions = conditions; % Save to data struct for later functions!

    for i = 1:length(conditions)
        cond = conditions{i};
        
        % Full Lebedev Grid
        tmp = data.ATF.data.(method).(cond).atf;
        tmp = permute(tmp,[3,2,1]);
        data.V_t_interp.(cond)  = tmp;
        
        tmp = fft(data.V_t_interp.(cond),data.nFFT,3);
        data.V_k_interp.(cond)  = tmp(:,:,1:end/2+1);

        % Horizontal Azimuth Grid
        tmp = data.ATF.data.(method).(cond).atf(:,loc,:);
        tmp = permute(tmp,[3,2,1]);
        data.V_t_az_interp.(cond) = tmp;

        tmp = fft(data.V_t_az_interp.(cond),data.nFFT,3);
        data.V_k_az_interp.(cond)  = tmp(:,:,1:end/2+1);
    end
end

function [coeffs,data] = compute_BSM_filters(objs, data, params)
%COMPUTE_BSM_FILTERS Compute filter coefficients for each variant
    disp("COMPUTE_BSM_FILTERS Compute filter coefficients for each variant")

    W = eye(size([objs.BSM.th_BSMgrid_vec,objs.BSM.ph_BSMgrid_vec],1));
    data.W = W;

    % Pre process HRTF earo objects
    hobj_bsm = process_hrtf(objs.BSM,params.HRTFpath,params.WignerDpath);

    % Compute coefficients
    disp("Reference")
    coeffs.REF = get_BSM_filters(objs.BSM, hobj_bsm, data.V_k_ref, data.W);

    % Loop through all dynamic conditions
    for i = 1:length(data.interp_conditions)
        cond = data.interp_conditions{i};
        disp(params.interp_method + " " + cond)
        coeffs.INTERP.(cond) = get_BSM_filters(objs.BSM, hobj_bsm, data.V_k_interp.(cond), data.W);
    end
end

function hrtf_hat = estimate_hrtf(objs, coeffs, data, params)
%ESTIMATE_HRTF Generate estimated HRTFs using filters
    disp("ESTIMATE_HRTF Generate estimated HRTFs using filters")
    disp("calculating over a high lebedev grid")

    perm = @(X) permute(X, [1 3 2]);  % Helper
    
    % Reference Renders
    V = data.V_k_ref;  
    hrtf_hat.lebedev.ls.bsm  = pagemtimes(perm(coeffs.REF.f_ls),  'ctranspose', V, 'none');
    hrtf_hat.lebedev.mls.bsm  = pagemtimes(perm(coeffs.REF.f_mls),  'ctranspose', V, 'none');

    V_az = data.V_k_az_ref;  
    hrtf_hat.az.ls.bsm  = pagemtimes(perm(coeffs.REF.f_ls),  'ctranspose', V_az, 'none');
    hrtf_hat.az.mls.bsm  = pagemtimes(perm(coeffs.REF.f_mls),  'ctranspose', V_az, 'none');

    % Interpolated Renders
    for i = 1:length(data.interp_conditions)
        cond = data.interp_conditions{i};
        
        V_leb = data.V_k_interp.(cond);
        hrtf_hat.lebedev.ls.(cond)   = pagemtimes(perm(coeffs.INTERP.(cond).f_ls),  'ctranspose', V_leb, 'none');
        hrtf_hat.lebedev.mls.(cond)  = pagemtimes(perm(coeffs.INTERP.(cond).f_mls),  'ctranspose', V_leb, 'none');
        
        V_az_interp = data.V_k_az_interp.(cond);
        hrtf_hat.az.ls.(cond)   = pagemtimes(perm(coeffs.INTERP.(cond).f_ls),  'ctranspose', V_az_interp, 'none');
        hrtf_hat.az.mls.(cond)  = pagemtimes(perm(coeffs.INTERP.(cond).f_mls),  'ctranspose', V_az_interp, 'none');
    end

    % Prepare the Reference HRIR alignments
    hobj_f_lebedev = data.hobj;
    hobj_f_lebedev.data = circshift(hobj_f_lebedev.data,hobj_f_lebedev.taps/2 ,2);
    hobj_f_lebedev      = hobj_f_lebedev.toFreq(data.nFFT);
    hobj_f_lebedev.data = hobj_f_lebedev.data(:, 1:ceil(data.nFFT/2)+1, :);
    hrir_ref_lebedev    = ifft_pos_half(hobj_f_lebedev.data);

    hobj_t_az = data.hobj;
    [~, loc] = ismember(data.omega_az, data.omega_bsm, 'rows');
    tmp = hobj_t_az.data(loc,:,:);
    hrir_ref_az = tmp;
    hrir_ref_az = circshift(hrir_ref_az,hobj_t_az.taps/2,2);
    
    % Post Processing Alignment
    disp("Aligning the estimations with the reference HRTF")
    
    hrtf_hat.lebedev.ls.bsm   = post_process_estimates(hrtf_hat.lebedev.ls.bsm,hrir_ref_lebedev,true,data.fs);
    hrtf_hat.lebedev.mls.bsm  = post_process_estimates(hrtf_hat.lebedev.mls.bsm,hrir_ref_lebedev,true,data.fs);

    hrtf_hat.az.ls.bsm        = post_process_estimates(hrtf_hat.az.ls.bsm,hrir_ref_az,false,data.fs);
    hrtf_hat.az.mls.bsm       = post_process_estimates(hrtf_hat.az.mls.bsm,hrir_ref_az,false,data.fs);

    for i = 1:length(data.interp_conditions)
        cond = data.interp_conditions{i};
        
        hrtf_hat.lebedev.ls.(cond)   = post_process_estimates(hrtf_hat.lebedev.ls.(cond),hrir_ref_lebedev,true,data.fs);
        hrtf_hat.lebedev.mls.(cond)  = post_process_estimates(hrtf_hat.lebedev.mls.(cond),hrir_ref_lebedev,true,data.fs);

        hrtf_hat.az.ls.(cond)   = post_process_estimates(hrtf_hat.az.ls.(cond),hrir_ref_az,false,data.fs);
        hrtf_hat.az.mls.(cond)  = post_process_estimates(hrtf_hat.az.mls.(cond),hrir_ref_az,false,data.fs);
    end

    hrtf_hat.az.ref = hrir_ref_az;
    tmp = fft(hrir_ref_lebedev,data.nFFT,2); 
    hrtf_hat.lebedev.ref = tmp(:,1:data.nFFT/2+1,:);
end

function [errors,data] = evaluate_errors(hrtf, data, objs, params)
%EVALUATE_ERRORS Compute ILD/ITD/NMSE/NMAGE/BSD metrics dynamically

    disp("EVALUATE_ERRORS Compute ILD/ITD/NMSE/NMAGE/BSD metrics")
    
    ild_f_band = [1.5e3, 8e3];
    gd_cut     = 1.2e3;
    f_band     = [20, data.fs/2];
    ERBstruct  = prepare_ERB(f_band, data.fs);
    
    spatial_bands = [20, 1000; 1000, 4000; 4000, 16000]; 
    f_vec_leb = linspace(0, data.fs/2, size(hrtf.lebedev.ls.bsm, 2)).';

    % 1. Reference Errors 
    [errors.ild.ls.REF,~]   = calc_ILD(hrtf.az.ref, ild_f_band, data.fs);
    errors.ild.mls.REF      = errors.ild.ls.REF;
    [errors.ild_s.ls.REF,~] = calc_ILD(hrtf.lebedev.ref, ild_f_band, data.fs);
    errors.ild_s.mls.REF    = errors.ild_s.ls.REF;
    errors.itd.ls.REF       = calc_ITD(hrtf.az.ref, gd_cut, data.fs, objs.BSM.freqs_sig);
    errors.itd.mls.REF      = errors.itd.ls.REF;

    % 2. Baseline BSM Absolute Errors
    [errors.ild.ls.bsm,~]   = calc_ILD(hrtf.az.ls.bsm, ild_f_band, data.fs);
    [errors.ild.mls.bsm,~]  = calc_ILD(hrtf.az.mls.bsm, ild_f_band, data.fs);
    [errors.ild_s.ls.bsm,~] = calc_ILD(hrtf.lebedev.ls.bsm, ild_f_band, data.fs);
    [errors.ild_s.mls.bsm,~]= calc_ILD(hrtf.lebedev.mls.bsm, ild_f_band, data.fs);
    errors.itd.ls.bsm       = calc_ITD(hrtf.az.ls.bsm, gd_cut, data.fs, objs.BSM.freqs_sig);
    errors.itd.mls.bsm      = calc_ITD(hrtf.az.mls.bsm, gd_cut, data.fs, objs.BSM.freqs_sig);

    [errors.nmse.ls.bsm.mu,errors.nmse.ls.bsm.std]   = calc_nmse(hrtf.lebedev.ls.bsm,hrtf.lebedev.ref);
    [errors.nmse.mls.bsm.mu,errors.nmse.mls.bsm.std] = calc_nmse(hrtf.lebedev.mls.bsm,hrtf.lebedev.ref);
    [errors.mag.ls.bsm.mu,errors.mag.ls.bsm.std]     = calc_mag(hrtf.lebedev.ls.bsm,hrtf.lebedev.ref);
    [errors.mag.mls.bsm.mu,errors.mag.mls.bsm.std]   = calc_mag(hrtf.lebedev.mls.bsm,hrtf.lebedev.ref);
    
    [errors.bsd.ls.bsm, data.f_c_bsd] = get_gammatone(hrtf.lebedev.ref,hrtf.lebedev.ls.bsm,f_band,data.fs,ERBstruct);
    [errors.bsd.mls.bsm,~]            = get_gammatone(hrtf.lebedev.ref,hrtf.lebedev.mls.bsm,f_band,data.fs,ERBstruct);

    errors.bsdr.ls.bsm  = calc_bsdr(hrtf.lebedev.ls.bsm, hrtf.lebedev.ref);
    errors.bsdr.mls.bsm = calc_bsdr(hrtf.lebedev.mls.bsm, hrtf.lebedev.ref);

    % 3. Dynamic Absolute & Relative Errors for Interpolations
    disp("Processing Dynamic Conditions...")
    
    errors.relative.spherical.bands = spatial_bands;
    errors.relative.spatial_bsdr.bands = spatial_bands;
    
    for i = 1:length(data.interp_conditions)
        cond = data.interp_conditions{i};
        
        % --- ABSOLUTE ERRORS ---
        [errors.ild.ls.(cond),~]   = calc_ILD(hrtf.az.ls.(cond), ild_f_band, data.fs);
        [errors.ild.mls.(cond),~]  = calc_ILD(hrtf.az.mls.(cond), ild_f_band, data.fs);
        [errors.ild_s.ls.(cond),~] = calc_ILD(hrtf.lebedev.ls.(cond), ild_f_band, data.fs);
        [errors.ild_s.mls.(cond),~]= calc_ILD(hrtf.lebedev.mls.(cond), ild_f_band, data.fs);
        
        errors.itd.ls.(cond)   = calc_ITD(hrtf.az.ls.(cond), gd_cut, data.fs, objs.BSM.freqs_sig);
        errors.itd.mls.(cond)  = calc_ITD(hrtf.az.mls.(cond), gd_cut, data.fs, objs.BSM.freqs_sig);

        [errors.nmse.ls.(cond).mu,errors.nmse.ls.(cond).std]   = calc_nmse(hrtf.lebedev.ls.(cond),hrtf.lebedev.ref);
        [errors.nmse.mls.(cond).mu,errors.nmse.mls.(cond).std] = calc_nmse(hrtf.lebedev.mls.(cond),hrtf.lebedev.ref);
        [errors.mag.ls.(cond).mu,errors.mag.ls.(cond).std]     = calc_mag(hrtf.lebedev.ls.(cond),hrtf.lebedev.ref);
        [errors.mag.mls.(cond).mu,errors.mag.mls.(cond).std]   = calc_mag(hrtf.lebedev.mls.(cond),hrtf.lebedev.ref);

        [errors.bsd.ls.(cond), ~] = get_gammatone(hrtf.lebedev.ref,hrtf.lebedev.ls.(cond),f_band,data.fs,ERBstruct);
        [errors.bsd.mls.(cond),~] = get_gammatone(hrtf.lebedev.ref,hrtf.lebedev.mls.(cond),f_band,data.fs,ERBstruct);

        errors.bsdr.ls.(cond)  = calc_bsdr(hrtf.lebedev.ls.(cond), hrtf.lebedev.ref);
        errors.bsdr.mls.(cond) = calc_bsdr(hrtf.lebedev.mls.(cond), hrtf.lebedev.ref);

        % --- RELATIVE ERRORS (vs Dense BSM) ---
        [errors.relative.nmse.ls.(cond).mu,  errors.relative.nmse.ls.(cond).std]  = calc_nmse(hrtf.lebedev.ls.(cond), hrtf.lebedev.ls.bsm);
        [errors.relative.nmse.mls.(cond).mu, errors.relative.nmse.mls.(cond).std] = calc_nmse(hrtf.lebedev.mls.(cond), hrtf.lebedev.mls.bsm);

        [errors.relative.mag.ls.(cond).mu,  errors.relative.mag.ls.(cond).std]  = calc_mag(hrtf.lebedev.ls.(cond), hrtf.lebedev.ls.bsm);
        [errors.relative.mag.mls.(cond).mu, errors.relative.mag.mls.(cond).std] = calc_mag(hrtf.lebedev.mls.(cond), hrtf.lebedev.mls.bsm);

        [errors.relative.bsd.ls.(cond), ~]  = get_gammatone(hrtf.lebedev.ls.bsm, hrtf.lebedev.ls.(cond), f_band, data.fs, ERBstruct);
        [errors.relative.bsd.mls.(cond), ~] = get_gammatone(hrtf.lebedev.mls.bsm, hrtf.lebedev.mls.(cond), f_band, data.fs, ERBstruct);

        errors.relative.bsdr.ls.(cond)  = calc_bsdr(hrtf.lebedev.ls.(cond), hrtf.lebedev.ls.bsm);
        errors.relative.bsdr.mls.(cond) = calc_bsdr(hrtf.lebedev.mls.(cond), hrtf.lebedev.mls.bsm);

        errors.relative.spherical.ls.(cond)  = calc_spatial_mag_bands(hrtf.lebedev.ls.(cond), hrtf.lebedev.ls.bsm, f_vec_leb, spatial_bands);
        errors.relative.spherical.mls.(cond) = calc_spatial_mag_bands(hrtf.lebedev.mls.(cond), hrtf.lebedev.mls.bsm, f_vec_leb, spatial_bands);

        errors.relative.spatial_bsdr.ls.(cond)  = calc_spatial_bsdr_bands(hrtf.lebedev.ls.(cond), hrtf.lebedev.ls.bsm, f_vec_leb, spatial_bands);
        errors.relative.spatial_bsdr.mls.(cond) = calc_spatial_bsdr_bands(hrtf.lebedev.mls.(cond), hrtf.lebedev.mls.bsm, f_vec_leb, spatial_bands);
    end

    % Swap ground-truth for Relative Spatial Cues plotting
    errors.relative.itd = errors.itd;
    errors.relative.itd.ls.REF  = errors.itd.ls.bsm;
    errors.relative.itd.mls.REF = errors.itd.mls.bsm;
    errors.relative.itd.ls  = rmfield(errors.relative.itd.ls, 'bsm');
    errors.relative.itd.mls = rmfield(errors.relative.itd.mls, 'bsm');

    errors.relative.ild = errors.ild;
    errors.relative.ild.ls.REF  = errors.ild.ls.bsm;
    errors.relative.ild.mls.REF = errors.ild.mls.bsm;
    errors.relative.ild.ls  = rmfield(errors.relative.ild.ls, 'bsm');
    errors.relative.ild.mls = rmfield(errors.relative.ild.mls, 'bsm');
end

function plot_results(errors, hrtf, data, objs, params)
%PLOT_RESULTS Generate plots

    % Add the interpolation method name to all figures and saves
    method_str = strrep(params.interp_method, '_', '-');

    % Plot the Original Absolute Errors (Against True HRTF)
    title_name_abs = sprintf("Absolute Binaural Errors (vs HRTF) [%s]", method_str);
    plot_combined_errors(objs.BSM, errors, data.f_c_bsd, rad2deg(data.omega_az(:,2)), title_name_abs, params.save);

    % Plot the New Relative Errors (Against Dense Array BSM)
    if isfield(errors, 'relative')
        title_name_rel = sprintf("Interpolation Penalty (vs Dense BSM) [%s]", method_str);
        plot_combined_errors(objs.BSM, errors.relative, data.f_c_bsd, rad2deg(data.omega_az(:,2)), title_name_rel, params.save);
    end

    title_name_map = sprintf("2D Spatial Error Maps (MagLS) [%s]", method_str);
    plot_2D_map_bands(errors.relative.spherical, data.omega_bsm, title_name_map, params.save, 'mls');
    
    title_name_map_bsdr = sprintf("2D Spatial BSDR Maps [%s]", method_str);
    plot_2D_map_bands_bsdr(errors.relative.spatial_bsdr, data.omega_bsm, title_name_map_bsdr, params.save, 'mls');
end

%% ===================== HELPER FUNCTIONS =====================
% Note: All underlying calculation and plotting functions below (adjust_volume, 
% calc_nmse, plot_2D_map_bands, etc.) remain fully intact.

function plot_spatial_diffuse_IC(coeffs, Vf, Hf, f_sig, lebedev_weights, algos_to_plot)
    % PLOT_SPATIAL_DIFFUSE_IC 
    % Calculates the Interaural Coherence (IC) of the spatial field by 
    % integrating across the 1730 Lebedev directions.
    
    Vf = permute(Vf,[1,3,2]);
    Hf = permute(Hf,[3,2,1]);

    [Q, nBins, K] = size(Vf);
    w = lebedev_weights(:) / sum(lebedev_weights); % Ensure normalized column vector
    
    % --- 1. Calculate Reference IC ---
    IC_ref = zeros(nBins, 1);
    for f = 1:nBins
        H_k = squeeze(Hf(:, f, :)); % [2 x K]
        C_ref = H_k * (w .* H_k');  % [2 x 2] Spatial Covariance
        
        c_ll = real(C_ref(1,1));
        c_rr = real(C_ref(2,2));
        c_lr = C_ref(1,2);
        
        IC_ref(f) = real(c_lr) / (sqrt(c_ll * c_rr) + 1e-12);
    end
    
    % --- 2. Calculate Estimated ICs ---
    IC_est = struct();
    for i = 1:length(algos_to_plot)
        name = algos_to_plot{i};
        if ~isfield(coeffs, name), continue; end
        
        W_algo = coeffs.(name).f_mls; % [Q x 2 x nBins]
        W_algo = permute(W_algo,[1,3,2]);
        IC_algo = zeros(nBins, 1);
        
        for f = 1:nBins
            W_f = squeeze(W_algo(:, :, f)); % [Q x 2]
            V_k = squeeze(Vf(:, f, :));     % [Q x K]
            
            % Synthesize the HRTF for all directions
            H_est = W_f' * V_k;             % [2 x K]
            
            % Compute Spatial Covariance
            C_est = H_est * (w .* H_est');  % [2 x 2]
            
            c_ll = real(C_est(1,1));
            c_rr = real(C_est(2,2));
            c_lr = C_est(1,2);
            
            IC_algo(f) = real(c_lr) / (sqrt(c_ll * c_rr) + 1e-12);
        end
        IC_est.(name) = IC_algo;
    end
    
    % --- 3. Plotting ---
    figure('Color', 'w', 'Name', 'Spatial Diffuse IC Analysis');
    plot(f_sig, IC_ref, 'k', 'LineWidth', 2, 'DisplayName', 'Reference (HRTF)');
    hold on;
    
    colors = lines(length(algos_to_plot));
    for i = 1:length(algos_to_plot)
        name = algos_to_plot{i};
        if isfield(IC_est, name)
            plot(f_sig, IC_est.(name), 'LineWidth', 1.5, 'Color', colors(i,:), 'DisplayName', name);
        end
    end
    
    set(gca, 'XScale', 'log');
    grid on;
    xlim([20, 20e3]);
    ylim([-0.2, 1.1]);
    xlabel('Frequency (Hz)');
    ylabel('Interaural Coherence (IC)');
    title('Spatial Diffuse IC (Integrated over Lebedev Grid)');
    legend('Location', 'southwest');
end

function c_BSM_constrained = apply_covariance_constraint_lebedev(c_BSM, ATF, HRTF, lebedev_weights)
    c_BSM = permute(c_BSM,[1,3,2]);
    ATF = permute(ATF,[1,3,2]);
    HRTF = permute(HRTF,[3,2,1]);

    [Q, nEars, nBins] = size(c_BSM);
    
    % 1. Format and Normalize the weights
    w = lebedev_weights(:); 
    w = w / sum(w); 
    
    c_BSM_constrained = zeros(size(c_BSM));
    
    for f = 1:nBins
        W_f = squeeze(c_BSM(:, :, f)); 
        V_f = squeeze(ATF(:, f, :));   
        H_f = squeeze(HRTF(:, f, :));  
        
        C_target = H_f * (w .* H_f'); 
        
        R_v = V_f * (w .* V_f'); 
        C_rendered = W_f' * R_v * W_f;
        
        beta = 1e-8 * trace(C_rendered);
        C_rendered_reg = C_rendered + beta * eye(2);
        
        M = sqrtm(C_target) * inv(sqrtm(C_rendered_reg));
        W_constrained = W_f * M';
        
        c_BSM_constrained(:, :, f) = W_constrained;
    end
    c_BSM_constrained = permute(c_BSM_constrained,[1,3,2]);
end

function c_BSM_constrained = apply_covariance_constraint(c_BSM, ATF, HRTF)
    c_BSM = permute(c_BSM,[1,3,2]);
    ATF = permute(ATF,[1,3,2]);
    HRTF = permute(HRTF,[3,2,1]);
    [Q, nEars, nBins] = size(c_BSM);
    K = size(ATF, 3); 
    
    c_BSM_constrained = zeros(size(c_BSM));
    
    for f = 1:nBins
        W_f = squeeze(c_BSM(:, :, f)); 
        V_f = squeeze(ATF(:, f, :));   
        H_f = squeeze(HRTF(:, f, :));  
        
        C_target = (H_f * H_f') / K; 
        
        R_v = (V_f * V_f') / K; 
        C_rendered = W_f' * R_v * W_f;
        
        beta = 1e-8 * trace(C_rendered);
        C_rendered_reg = C_rendered + beta * eye(2);
        
        M = sqrtm(C_target) * inv(sqrtm(C_rendered_reg));
        W_constrained = W_f * M';
        
        c_BSM_constrained(:, :, f) = W_constrained;
    end
    c_BSM_constrained = permute(c_BSM_constrained,[1,3,2]);
end
    
function params = init_params(beta,arraysetup, base_path, save_folder_path)
    params.plot_figures = true;
    params.beta   = beta;
    params.base   = base_path;
    params.save   = base_path + save_folder_path + "/beta_" + num2str(beta) + "/";
    params.angles       = [15,60]; 
    params.alpha        = 1;
    params.arrayType    = arraysetup.arrayType;
    params.M            = arraysetup.M;
    params.head_rot_az  = 0;
    params.source_distribution = 0;
    params.Q                   = 36;
    params.f_cut_magLS         = 1.5e3;
    params.HRTFpath    = base_path + "/HRTF/HRIR_L2702_koln.sofa";
    params.WignerDpath = base_path + "/third_party/WignerD/WignerDMatrix_diagN=32.mat";
    params.ATFpath     = base_path + "/ATF/aria_interpolated.mat";
end

function data = load_and_prepare_data(params)
    startup_script(params.base)
    hobj       = sofaToEaro(convertStringsToChars(params.HRTFpath));
    omega_hrtf = [hobj.sourceGrid.elevation,hobj.sourceGrid.azimuth,hobj.sourceGrid.r];
    ATF = load(params.ATFpath).aria;
    ATF.IR = ATF.IR_interpolated;
    ATF.IR = permute(ATF.IR,[1,3,2]);
    omega_atf = [ATF.lebedev_elevation,ATF.lebedev_azimuth]; %#ok<NASGU>
    az_res = 1;
    phi_az = deg2rad(linspace(-180,180,360/az_res).');
    th_az  = deg2rad(90*ones(size(phi_az)));
    r_az   = ones(size(phi_az));
    omega_az = [th_az, phi_az, r_az];
    tmp1 = 2^(nextpow2(size(ATF.IR,3)));
    tmp2 = 2^(nextpow2(size(hobj.data,2)));
    nFFT = max(tmp1,tmp2);
    ATF.IR = cat(3, ATF.IR, zeros(size(ATF.IR,1),size(ATF.IR,2),nFFT-size(ATF.IR,3)));
    hobj.data = cat(2,hobj.data,zeros(size(hobj.data,1),nFFT-size(hobj.data,2),size(hobj.data,3)));
    hobj.taps = nFFT;
    data.hobj = hobj;
    data.ATF = ATF;
    data.omega_hrtf = omega_hrtf;
    data.omega_az   = omega_az;
    data.nFFT = nFFT;
    data.fs   = hobj.fs;
end

function hrir = ifft_pos_half(hrtf)
    nFFT = 2*(size(hrtf,2)-1);
    H_ref_full = zeros(size(hrtf,1), nFFT, size(hrtf,3));
    H_ref_full(:, 1:nFFT/2+1, :) = hrtf;
    H_ref_full(:, nFFT/2+2:end, :) = conj(flip(hrtf(:, 2:nFFT/2, :), 2));
    hrir = ifft(H_ref_full, nFFT, 2, 'symmetric');
end

function h_out = post_process_estimates(h_in,h_ref,is_freq,fs)
    target_lufs = -23;
    h_in = permute(h_in,[2,3,1]);
    nFFT = 2*(size(h_in,2)-1);
    h_ref_f = fft(h_ref, nFFT, 2);
    h_ref_f = h_ref_f(:,1:nFFT/2+1,:);
    f_vec = linspace(0,fs/2,nFFT/2+1).';
    cutoff_f = 500;
    [~,cutoff_bin] = min(abs(f_vec-cutoff_f));
    opt_method = 'energy';
    [h_in, alpha] = adjust_volume(h_in, h_ref_f, opt_method, cutoff_bin);
    h_in_t = ifft_pos_half(h_in);
    if is_freq
        h_in_f = fft(h_in_t, nFFT, 2);
        h_out = h_in_f(:,1:nFFT/2+1,:);
    else
        h_out = h_in_t;
    end
end

function [x_adj, alpha] = adjust_volume(x, y, opt_method, cutoff_bin)
    if nargin < 3 || isempty(opt_method)
        opt_method = 'none';
    end
    if nargin < 4 || isempty(cutoff_bin)
        cutoff_bin = size(x, 2); 
    end
    alpha = 1; 
    if strcmpi(opt_method, 'none')
        x_adj = x;
        return;
    end
    X_opt = abs(x(:, 1:cutoff_bin, :));
    Y_opt = abs(y(:, 1:cutoff_bin, :));
    X_flat = X_opt(:);
    Y_flat = Y_opt(:);
    switch lower(opt_method)
        case 'least_squares'
            alpha = sum(X_flat .* Y_flat) / sum(X_flat .^ 2);
        case 'energy'
            alpha = sqrt(sum(Y_flat .^ 2) / sum(X_flat .^ 2));
        otherwise
            error('Unknown optimization method.');
    end
    x_adj = alpha * x;
end

function spatial_err = calc_spatial_mag_bands(x, y, f_vec, bands)
    num_bands = size(bands, 1);
    num_dirs = size(x, 1);
    spatial_err = zeros(num_dirs, num_bands);
    error_squared = abs(abs(x) - abs(y)).^2;
    power_ref = abs(y).^2;
    for b = 1:num_bands
        [~, b_start] = min(abs(f_vec - bands(b, 1)));
        [~, b_end]   = min(abs(f_vec - bands(b, 2)));
        err_band = error_squared(:, b_start:b_end, :);
        ref_band = power_ref(:, b_start:b_end, :);
        mse_f = mean(err_band, 2); 
        pref_f = mean(ref_band, 2);
        eps_val = 1e-12;
        mag_err_linear = mse_f ./ (pref_f + eps_val);
        spatial_err(:, b) = 10 * log10(mean(mag_err_linear, 3));
    end
end

function [nmse, nmse_std] = calc_mag(x, y)
    error_squared = abs(abs(x) - abs(y)).^2;
    mse_dir = mean(error_squared, 1); 
    std_dir = std(error_squared, 0, 1); 
    power_ref = mean(abs(y).^2, 1); 
    eps_val = 1e-12;
    nmse = mse_dir ./ (power_ref + eps_val); 
    nmse_std = std_dir ./ (power_ref + eps_val); 
    nmse = squeeze(nmse);
    nmse_std = squeeze(nmse_std);
end

function bsdr = calc_bsdr(x, y)
    power_ref = mean(abs(y).^2, 1); 
    power_dist = mean(abs(x - y).^2, 1); 
    eps_val = 1e-12;
    bsdr_val = 10 * log10((power_ref + eps_val) ./ (power_dist + eps_val));
    bsdr = squeeze(bsdr_val); 
end

function [nmse, nmse_std] = calc_nmse(x, y)
    error_squared = abs(x - y).^2;
    mse_dir = mean(error_squared, 1); 
    std_dir = std(error_squared, 0, 1); 
    power_ref = mean(abs(y).^2, 1); 
    eps_val = 1e-12;
    nmse = mse_dir ./ (power_ref + eps_val); 
    nmse_std = std_dir ./ (power_ref + eps_val); 
    nmse = squeeze(nmse);
    nmse_std = squeeze(nmse_std);
end

function alpha = get_optimal_gain(x, y)
    x_flat = x(:);
    y_flat = y(:);
    numerator = sum(real(conj(x_flat) .* y_flat));
    denominator = sum(abs(x_flat).^2);
    eps_val = 1e-12; 
    alpha = numerator / (denominator + eps_val);
end

function [ILD_no_av,f_c] = calc_ILD(P_t,f_band,fs)
    P_t_l = P_t(:,:,1).';
    P_t_r = P_t(:,:,2).';
    [ILD_no_av,f_c,~] = AKerbILD(P_t_l, P_t_r, f_band, fs);
end

function ITD = calc_ITD(H_t,gd_cut,fs,f_vec)
    [~,gd_cut_idx] = min(abs(f_vec- gd_cut));
    nfft = (length(f_vec)-1)*2;
    group_delays_L = group_delay_multi_channel(H_t(:,:,1).',nfft);
    group_delays_R = group_delay_multi_channel(H_t(:,:,2).',nfft);
    TOA_L = mean(group_delays_L(1:gd_cut_idx,:),1);
    TOA_R = mean(group_delays_R(1:gd_cut_idx,:),1);
    ITD = TOA_R - TOA_L; 
    ITD = (ITD/fs)*1e6;  
end

function group_delays = group_delay_multi_channel(impulse_response, N_fft)
    if nargin < 2
        N_fft = size(impulse_response, 1);  
    end
    [N, ch] = size(impulse_response);
    n = (0:N-1)';
    nh = impulse_response .* n;
    dft_h = fft(impulse_response, N_fft, 1) / N;
    dft_nh = fft(nh, N_fft, 1) / N;
    eps_val = 1e-8;
    group_delays = real(dft_nh ./ (dft_h + eps_val));
    group_delays = group_delays(1:floor(N_fft/2)+1, :);
    if any(isnan(group_delays), 'all')
        error('NaNs in group delay computation');
    end
end

function spatial_bsdr = calc_spatial_bsdr_bands(x, y, f_vec, bands)
    num_bands = size(bands, 1);
    num_dirs = size(x, 1);
    spatial_bsdr = zeros(num_dirs, num_bands);
    power_ref = abs(y).^2;
    power_dist = abs(x - y).^2;
    for b = 1:num_bands
        [~, b_start] = min(abs(f_vec - bands(b, 1)));
        [~, b_end]   = min(abs(f_vec - bands(b, 2)));
        p_ref_band = mean(power_ref(:, b_start:b_end, :), 2);
        p_dist_band = mean(power_dist(:, b_start:b_end, :), 2);
        eps_val = 1e-12;
        bsdr_linear = (p_ref_band + eps_val) ./ (p_dist_band + eps_val);
        spatial_bsdr(:, b) = 10 * log10(mean(bsdr_linear, 3));
    end
end

function plot_spherical_bands(e_spherical, omega_bsm, title_name, save_folder, opt_type)
    algos = fieldnames(e_spherical.(opt_type));
    bands = e_spherical.bands;
    num_bands = size(bands, 1);
    el = omega_bsm(:, 1);
    az = omega_bsm(:, 2);
    X = sin(el) .* cos(az);
    Y = sin(el) .* sin(az);
    Z = cos(el);
    fig = figure('Name', sprintf('%s - %s', title_name, opt_type), 'Color', 'w', 'Position', [100, 100, 1200, 900]);
    t = tiledlayout(numel(algos), num_bands, 'Padding', 'compact', 'TileSpacing', 'none');
    band_names = {'Low (20 Hz - 1 kHz)', 'Mid (1 kHz - 4 kHz)', 'High (4 kHz - 16 kHz)'};
    for a = 1:numel(algos)
        name = algos{a};
        err_data = e_spherical.(opt_type).(name); 
        for b = 1:num_bands
            ax = nexttile;
            scatter3(X, Y, Z, 25, err_data(:, b), 'filled');
            axis equal tight off;
            view(-35, 20); 
            colormap(ax, 'turbo'); 
            clim([-35, 5]); 
            if a == 1
                title(band_names{b}, 'FontSize', 12);
            end
            if b == 1
                text(-1.8, 0, 0, strrep(name, '_', ' '), 'FontSize', 12, 'FontWeight', 'bold', 'Rotation', 90, 'HorizontalAlignment', 'center');
            end
        end
    end
    cb = colorbar;
    cb.Layout.Tile = 'east';
    cb.Label.String = 'Magnitude Error [dB]';
    cb.FontSize = 11;
    if nargin >= 4 && ~isempty(save_folder)
        fig_name = fullfile(save_folder, sprintf('%s_%s.fig', strrep(title_name, ' ', '_'), opt_type));
        savefig(fig, fig_name);
    end
end

function plot_combined_errors(BSMobj, e, fc, omega_az_deg, title_name, save_folder)
    algos = fieldnames(e.nmse.ls);
    colors = lines(numel(algos));
    f_sig = BSMobj.freqs_sig.'; 
    f_erb = fc(:);              
    optimization = {'mls'}; 
    for opt_idx = 1:numel(optimization)
        opt_type = optimization{opt_idx};
        fig = figure('Name', sprintf('%s - %s', title_name, opt_type), 'Color', 'w'); 
        t = tiledlayout(2, 4, 'Padding', 'compact', 'TileSpacing', 'compact');
        metrics = {'nmse', 'mag', 'bsd', 'bsdr'};
        titles = {'NMSE', 'Magnitude Error', 'BSD', 'BSDR'};
        for i = 1:length(metrics)
            ax = nexttile; 
            hold on;
            curr_metric = metrics{i};
            if strcmp(curr_metric, 'bsd')
                f_curr = f_erb;
            else
                f_curr = f_sig;
            end
            for k = 1:numel(algos)
                name = algos{k};
                if strcmp(curr_metric, 'nmse')
                    mu_lin  = mean(e.nmse.(opt_type).(name).mu, 2);
                    std_lin = mean(e.nmse.(opt_type).(name).std, 2);
                    mu_plot = 10*log10(mu_lin);
                    sigma   = 10*log10(mu_lin + std_lin) - mu_plot;
                    y_label_str = 'NMSE (dB)';
                    y_lims = [-40, 10];
                elseif strcmp(curr_metric, 'mag')
                    mu_lin  = mean(e.mag.(opt_type).(name).mu, 2);
                    std_lin = mean(e.mag.(opt_type).(name).std, 2);
                    mu_plot = 10*log10(mu_lin);
                    sigma   = 10*log10(mu_lin + std_lin) - mu_plot;
                    y_label_str = 'MagError (dB)';
                    y_lims = [-40, 10];
                elseif strcmp(curr_metric, 'bsdr')
                    bsdr_raw = e.bsdr.(opt_type).(name);
                    mu_plot  = mean(bsdr_raw, 2); 
                    sigma    = std(bsdr_raw, 0, 2); 
                    y_label_str = 'BSDR (dB)';
                    y_lims = [-10, 45]; 
                else 
                    bsd_raw = mean(e.bsd.(opt_type).(name), 3); 
                    mu_plot = mean(bsd_raw, 2);
                    sigma   = std(bsd_raw, 0, 2);
                    y_label_str = 'BSD (dB)';
                    y_lims = [0, 20];
                end
                fill([f_curr; flipud(f_curr)], [mu_plot - sigma; flipud(mu_plot + sigma)], ...
                     colors(k,:), 'FaceAlpha', 0.15, 'EdgeColor', 'none', 'HandleVisibility', 'off');
                plot(f_curr, mu_plot, 'LineWidth', 1.2, 'Color', colors(k,:));
            end
            set(ax, 'XScale', 'log');
            grid on;
            xlim([20, 20e3]);
            ylim(y_lims);
            title(titles{i});
            ylabel(y_label_str);
            xlabel('Frequency (Hz)');
        end
        omega_az_wrapped = mod(omega_az_deg + 180, 360) - 180;
        [omega_az_sorted, sort_idx] = sort(omega_az_wrapped);
        ax_itd = nexttile([1 2]); 
        hold on;
        ref_itd = e.itd.(opt_type).REF;
        for k = 1:numel(algos)
            name = algos{k};
            if isfield(e.itd.(opt_type), name)
                err_itd = abs(ref_itd - e.itd.(opt_type).(name));
                plot(omega_az_sorted, err_itd(sort_idx), 'LineWidth', 1.5, 'Color', colors(k,:));
            end
        end
        theta_folded = abs(mod(omega_az_sorted + 90, 180) - 90);
        jnd_itd_curve = 19 + 0.012 * (theta_folded.^2);
        plot(omega_az_sorted, jnd_itd_curve, '--k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
        text(min(omega_az_sorted) + 2, 28, 'JND', 'FontSize', 9, 'VerticalAlignment', 'bottom');
        xlim([min(omega_az_sorted), max(omega_az_sorted)]);
        ylim([0,300]);
        xlabel('Incident Angle [deg]');
        ylabel('ITD Error [\mu s]');
        title('ITD Error');
        grid on;
        ax_ild = nexttile([1 2]); 
        hold on;
        ref_ild = squeeze(mean(e.ild.(opt_type).REF, 1)); 
        for k = 1:numel(algos)
            name = algos{k};
            if isfield(e.ild.(opt_type), name)
                val_ild = squeeze(mean(e.ild.(opt_type).(name), 1));
                err_ild = abs(ref_ild - val_ild);
                plot(omega_az_sorted, err_ild(sort_idx), 'LineWidth', 1.5, 'Color', colors(k,:));
            end
        end
        yline(1, '--k', 'JND (1 dB)', 'LineWidth', 1.5, 'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');
        xlim([min(omega_az_sorted), max(omega_az_sorted)]);
        ylim([0,10]);
        xlabel('Incident Angle [deg]');
        ylabel('ILD Error [dB]');
        title('ILD Error (Frequency Averaged)');
        grid on;
        lgd = legend(ax_ild, algos, 'Orientation', 'horizontal', 'Location', 'southoutside');
        lgd.Layout.Tile = 'south';
        if nargin >= 6 && ~isempty(save_folder)
            fig_name = fullfile(save_folder, sprintf('%s_%s_combined.fig', strrep(title_name, ' ', '_'), opt_type));
            savefig(fig, fig_name);
        end
    end
end

function plot_2D_map_bands_bsdr(e_spatial_bsdr, omega_bsm, title_name, save_folder, opt_type)
    algos = fieldnames(e_spatial_bsdr.(opt_type));
    bands = e_spatial_bsdr.bands;
    num_bands = size(bands, 1);
    el_rad = omega_bsm(:, 1);
    az_rad = omega_bsm(:, 2);
    el_deg = 90 - rad2deg(el_rad); 
    az_deg = mod(rad2deg(az_rad) + 180, 360) - 180;
    [AZ_grid, EL_grid] = meshgrid(linspace(-180, 180, 360), linspace(-90, 90, 180));
    fig = figure('Name', sprintf('%s - %s', title_name, opt_type), 'Color', 'w', 'Position', [150, 150, 1200, 800]);
    t = tiledlayout(numel(algos), num_bands, 'Padding', 'compact', 'TileSpacing', 'compact');
    band_names = {'Low (20 Hz - 1 kHz)', 'Mid (1 kHz - 4 kHz)', 'High (4 kHz - 16 kHz)'};
    for a = 1:numel(algos)
        name = algos{a};
        err_data = e_spatial_bsdr.(opt_type).(name);
        for b = 1:num_bands
            ax = nexttile;
            ERR_grid = griddata(az_deg, el_deg, err_data(:, b), AZ_grid, EL_grid, 'natural');
            contourf(ax, AZ_grid, EL_grid, ERR_grid, 100, 'LineColor', 'none');
            colormap(ax, 'turbo');
            clim([0, 40]); 
            set(ax, 'Layer', 'top'); 
            grid on;
            xticks([-180, -90, 0, 90, 180]);
            yticks([-90, 0, 90]);
            if a == numel(algos)
                xticklabels({'-180', '-90 (L)', '0 (Front)', '90 (R)', '180'});
                xlabel('Azimuth [deg]');
            else
                xticklabels({});
            end
            if b == 1
                yticklabels({'-90 (Down)', '0 (Eq)', '90 (Up)'});
                ylabel(sprintf('%s\nElev [deg]', strrep(name, '_', ' ')), 'FontWeight', 'bold');
            else
                yticklabels({});
            end
            if a == 1
                title(band_names{b}, 'FontSize', 12);
            end
        end
    end
    cb = colorbar;
    cb.Layout.Tile = 'east';
    cb.Label.String = 'BSDR [dB]';
    cb.FontSize = 11;
    if nargin >= 4 && ~isempty(save_folder)
        fig_name = fullfile(save_folder, sprintf('%s_2DMap_%s.fig', strrep(title_name, ' ', '_'), opt_type));
        savefig(fig, fig_name);
    end
end

function plot_2D_map_bands(e_spherical, omega_bsm, title_name, save_folder, opt_type)
    algos = fieldnames(e_spherical.(opt_type));
    bands = e_spherical.bands;
    num_bands = size(bands, 1);
    el_rad = omega_bsm(:, 1);
    az_rad = omega_bsm(:, 2);
    el_deg = 90 - rad2deg(el_rad); 
    az_deg = mod(rad2deg(az_rad) + 180, 360) - 180;
    [AZ_grid, EL_grid] = meshgrid(linspace(-180, 180, 360), linspace(-90, 90, 180));
    fig = figure('Name', sprintf('%s - %s', title_name, opt_type), 'Color', 'w', 'Position', [100, 100, 1200, 800]);
    t = tiledlayout(numel(algos), num_bands, 'Padding', 'compact', 'TileSpacing', 'compact');
    band_names = {'Low (20 Hz - 1 kHz)', 'Mid (1 kHz - 4 kHz)', 'High (4 kHz - 16 kHz)'};
    for a = 1:numel(algos)
        name = algos{a};
        err_data = e_spherical.(opt_type).(name);
        for b = 1:num_bands
            ax = nexttile;
            ERR_grid = griddata(az_deg, el_deg, err_data(:, b), AZ_grid, EL_grid, 'natural');
            contourf(ax, AZ_grid, EL_grid, ERR_grid, 100, 'LineColor', 'none');
            colormap(ax, 'turbo');
            clim([-35, 5]); 
            set(ax, 'Layer', 'top'); 
            grid on;
            xticks([-180, -90, 0, 90, 180]);
            yticks([-90, 0, 90]);
            if a == numel(algos)
                xticklabels({'-180', '-90 (L)', '0 (Front)', '90 (R)', '180'});
                xlabel('Azimuth [deg]');
            else
                xticklabels({});
            end
            if b == 1
                yticklabels({'-90 (Down)', '0 (Eq)', '90 (Up)'});
                ylabel(sprintf('%s\nElev [deg]', strrep(name, '_', ' ')), 'FontWeight', 'bold');
            else
                yticklabels({});
            end
            if a == 1
                title(band_names{b}, 'FontSize', 12);
            end
        end
    end
    cb = colorbar;
    cb.Layout.Tile = 'east';
    cb.Label.String = 'Magnitude Error [dB]';
    cb.FontSize = 11;
    if nargin >= 4 && ~isempty(save_folder)
        fig_name = fullfile(save_folder, sprintf('%s_2DMap_%s.fig', strrep(title_name, ' ', '_'), opt_type));
        savefig(fig, fig_name);
    end
end