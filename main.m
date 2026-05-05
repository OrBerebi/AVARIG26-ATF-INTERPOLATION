clear
clc 
close all
restoredefaultpath;

base_path =  string(pwd);
startup_script(base_path)


% Define the interpolation method HERE
interp_method = 'TIK_SH'; % 'OBTA_NN' or'SUpDEq_NN' or 'TIK_SH'

% Define the *relative* path to the results folder within base_path
% Dynamically use the method name so you don't overwrite your results!
figures_save_folder = sprintf("/results/29_04_26_aria_atf_%s/", lower(interp_method));

% WBSM parameter
beta = 0.01;

% array config
arraysetup.M            = 7;  % num of mics
arraysetup.arrayType    = 6;  % aria array
arraysetup.sphereType   = "rigid";
arraysetup.fs           = 48e3; 
[arraysetup.th_array, ~, arraysetup.ph_array, arraysetup.r_array] = ...
    BSM_toolbox.GetArrayPositions(arraysetup.arrayType, arraysetup.M, 0);

fprintf('Pre-loading data structures...\n');
dummy_params    = init_params_local(1, base_path, figures_save_folder);
dummy_params.fs = arraysetup.fs;
data_static     = load_and_prepare_data_local(dummy_params);
data_static.HRTFpath = dummy_params.HRTFpath;
data_static.ATFpath = dummy_params.ATFpath;

plot_anechoic_analysis = true;
% --- NOTE: Pass interp_method as the 6th argument ---
anechoic_analysis(arraysetup, base_path, figures_save_folder, data_static, plot_anechoic_analysis, interp_method);




%% ================= COPIED HELPERS FOR DATA LOADING =================
function params = init_params_local(beta, base_path, save_folder_path)
    params.beta   = beta;
    params.base   = base_path;
    params.save   = base_path + save_folder_path + "/beta_" + num2str(beta) + "/";
    params.HRTFpath    = base_path + "/HRTF/HRIR_L2702_koln.sofa";
    params.ATFpath     = base_path + "/ATF/atfs_upsampled.mat";
    %params.ATFpath     = base_path + "/ATF/atfs_simulated.mat";
end

function data = load_and_prepare_data_local(params)
    hobj       = sofaToEaro(convertStringsToChars(params.HRTFpath));
    hobj.shutUp = true;

    if hobj.fs ~= params.fs
        hobj = hobj.resampleData(params.fs);
        %hobj.fs = params.fs;
    end
    ATF = load(params.ATFpath).atfs_upsampled;
    %ATF = load(params.ATFpath).atfs_simulated;

    if ATF.fs ~= params.fs
        disp("Warning! ATF fs is not matching!")
    end

    omega_atf = [ATF.target_grid.theta.',ATF.target_grid.phi.',ones(size(ATF.target_grid.phi.'))];

    % Interpulate the HRTF to match the grid of the ATF
    hobj = hobj.toSH(44,'SRC');
    hobj = hobj.toSpace('SRC',omega_atf(:,1),omega_atf(:,2));
    hobj.data = real(hobj.data);
    hobj.nData = size(hobj.data,1);
    omega_hrtf = omega_atf;

    % get the az grid
    diff = abs(omega_atf(:,1) - pi/2) < 1e-6;
    omega_az = omega_atf(diff,:);

    tmp1 = 2^(nextpow2(size(ATF.data.reference,1)));
    tmp2 = 2^(nextpow2(size(hobj.data,2)));
    nFFT = max([tmp1,tmp2,2^10]);

    ATF = pad_ATF_structure(ATF, nFFT);
    hobj.data = cat(2,hobj.data,zeros(size(hobj.data,1),nFFT-size(hobj.data,2),size(hobj.data,3)));
    hobj.taps = nFFT;
    


    data.hobj       = hobj;
    data.ATF        = ATF;
    data.omega_atf  = omega_atf;
    data.omega_hrtf = omega_hrtf;
    data.omega_az   = omega_az;
    data.nFFT       = nFFT;
    data.fs         = hobj.fs;





    % ATF.IR = ATF.IR_interpolated;
    % %ATF.IR = permute(ATF.IR,[1,3,2]);
    % 
    %  if ATF.fs ~= params.fs
    %     gComDiv = gcd(double(ATF.fs), params.fs);
    %     p = double(params.fs / gComDiv);
    %     q = double(ATF.fs / gComDiv);
    %     newData = zeros(size(ATF.IR,1), ceil(size(ATF.IR,2) * (p/q)), size(ATF.IR,3));
    %      % Resample the SH RIRs (Optional, but good for completeness)
    %     for ii=1:size(ATF.IR,1)
    %        newData(ii,:,:) = resample(squeeze(ATF.IR(ii,:,:)),p,q);
    %     end
    %     ATF.IR = newData;
    % 
    % end
    % ATF.IR = permute(ATF.IR,[1,3,2]);
    % % Azimuth plane grid
    % az_res = 1;
    % %phi_az = deg2rad(linspace(0,180,180/az_res).');
    % phi_az = deg2rad(linspace(-180,180,360/az_res).');
    % 
    % th_az  = deg2rad(90*ones(size(phi_az)));
    % r_az   = ones(size(phi_az));
    % omega_az = [th_az, phi_az, r_az];
    % 
    % tmp1 = 2^(nextpow2(size(ATF.IR,3)));
    % tmp2 = 2^(nextpow2(size(hobj.data,2)));
    % nFFT = max([tmp1,tmp2,2^10]);
    % %nFFT = 2^10;
    % 
    % ATF.IR = cat(3, ATF.IR, zeros(size(ATF.IR,1),size(ATF.IR,2),nFFT-size(ATF.IR,3)));
    % hobj.data = cat(2,hobj.data,zeros(size(hobj.data,1),nFFT-size(hobj.data,2),size(hobj.data,3)));
    % hobj.taps = nFFT;
    % 
    % data.hobj = hobj;
    % data.ATF = ATF;
    % data.omega_atf  = [ATF.lebedev_elevation,ATF.lebedev_azimuth,ones(size(ATF.lebedev_azimuth))];
    % %data.omega_atf.phi = ATF.lebedev_azimuth;
    % %data.omega_atf.r = ones(size(data.omega_atf.th));
    % data.omega_hrtf = omega_hrtf;
    % data.omega_az   = omega_az;
    % data.nFFT = nFFT;
    % data.fs   = hobj.fs;



end


function ATF_out = pad_ATF_structure(ATF_in, nFFT)
    % Creates a copy of the input structure to hold the padded data
    ATF_out = ATF_in;
    
    % Get all the 'method' fields dynamically (reference, OBTA_NN, SUpDEq_NN, etc.)
    methods = fieldnames(ATF_out.data);
    
    for m = 1:length(methods)
        method_name = methods{m};
        
        % Check if the current method is 'reference' (has no 'N' sub-level)
        if strcmp(method_name, 'reference')
            if isfield(ATF_out.data.(method_name), 'atf')
                original_atf = ATF_out.data.(method_name).atf;
                ATF_out.data.(method_name).atf = pad_time_domain(original_atf, nFFT);
            end
            
        else
            % For OBTA_NN, SUpDEq_NN, and any other methods with an 'N' sub-level
            Ns = fieldnames(ATF_out.data.(method_name));
            
            for n_idx = 1:length(Ns)
                N_str = Ns{n_idx};
                
                % Check if the 'atf' field exists in this sub-level
                if isfield(ATF_out.data.(method_name).(N_str), 'atf')
                    original_atf = ATF_out.data.(method_name).(N_str).atf;
                    ATF_out.data.(method_name).(N_str).atf = pad_time_domain(original_atf, nFFT);
                end
            end
        end
    end
end

% --- Local Helper Function --- %
function padded_atf = pad_time_domain(atf_matrix, nFFT)
    % Gets current dimensions: [time_Samples, directions, channels]
    [T, D, C] = size(atf_matrix);
    
    if T < nFFT
        % Preallocate a zero matrix of the target size, keeping original data type
        padded_atf = zeros(nFFT, D, C, class(atf_matrix));
        % Insert the original data into the beginning
        padded_atf(1:T, :, :) = atf_matrix;
    elseif T > nFFT
        % Optional: Truncate if the time samples somehow exceed nFFT
        padded_atf = atf_matrix(1:nFFT, :, :);
    else
        % If it's already exactly nFFT, do nothing
        padded_atf = atf_matrix;
    end
end

