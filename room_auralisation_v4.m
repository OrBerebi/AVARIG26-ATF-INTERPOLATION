function res_out = room_auralisation_v4(roomsetup, arraysetup, simType, V_k_ref, omega_atf)
% ROOM_AURALISATION_V4 (Hybrid Direct-Path Edition)
% 
% Uses the centralized V_k_ref and omega_atf loaded uniformly in Stage 1.

shutup        = roomsetup.shutup;
R             = roomsetup.R;
S             = roomsetup.S;
freq_bands    = roomsetup.freq_bands;
roomDim       = roomsetup.roomDim;
arrayPos      = roomsetup.arrayPos;
sourcePos     = roomsetup.sourcePos;
arrayType     = arraysetup.arrayType;
sig_gender    = roomsetup.sig_gender;
direct_flag   = roomsetup.direct_flag;
diffuese_flag = roomsetup.diffuese_flag;
specular_flag = roomsetup.specular_flag;
fs_out        = roomsetup.fs;
roomsim_fs    = roomsetup.roomsim_fs;
N_PW          = roomsetup.N_PW;
c             = roomsetup.c;
M             = arraysetup.M;

if isfield(roomsetup, 'src_gain')
    src_gain = roomsetup.src_gain;
else
    src_gain = 1.0; 
end

%% === 1. EXTRACT PARAMETRIC ROOM DATA ===
switch simType
    case 'Tom'
        refCoef = R;
        N_INFTY = N_PW;
        Anechoic = ~(diffuese_flag || specular_flag);
        
        % Calculate all parametric reflections
        parametric = image_method.calc_parametric_rir(roomDim, sourcePos, arrayPos, refCoef, ...
            "max_reflection_order", 50, "angle_dependence", true, "zero_first_delay", false);
        
        % Split into Direct Sound (Order 0) and Reverberation (Order > 0)
        param_direct = parametric(1, :);
        param_reverb = parametric(2:end, :);
        
        if Anechoic
            param_reverb = []; % Clear reverb if anechoic
        end
        
        % Generate the Spherical Harmonic RIR for the REVERB ONLY
        if ~isempty(param_reverb)
            [RIR_SH_t_reverb, ~, roomParams] = image_method.rir_from_parametric(roomsim_fs, param_reverb.delay, param_reverb.amp, param_reverb.omega, "array_type", "anm", "N", N_INFTY);
            %DRR = roomParams.DRR; T60 = roomParams.T60; Rc  = roomParams.rd;
            DRR = roomParams.DRR; T60 = roomParams.T60; 
        else
            RIR_SH_t_reverb = zeros(1024, (N_INFTY+1)^2); % Empty buffer
            DRR = Inf; T60 = 0; Rc = Inf;
        end
        
    otherwise
        error('Only "Tom" simType is supported for the Hybrid approach.');
end

% Apply source gain to reverb
RIR_SH_t_reverb = RIR_SH_t_reverb * src_gain;

% Resample SH Reverb to target processing FS
if fs_out ~= roomsim_fs
    gComDiv = gcd(roomsim_fs, fs_out);
    p = double(fs_out / gComDiv);
    q = double(roomsim_fs / gComDiv);
    RIR_SH_t_reverb  = resample(RIR_SH_t_reverb, p, q);
end

% Truncate tail based on T60
if diffuese_flag || specular_flag
    t_vec = (1:size(RIR_SH_t_reverb,1))*(1/fs_out);
    [~,min_idx] = min(abs(t_vec - T60));
    RIR_SH_t_reverb = RIR_SH_t_reverb(1:min_idx,:);
end


%% === 2. REVERB PATH (SH DOMAIN + TIKHONOV) ===
% We no longer instantiate an array object. We use the uniformly passed V_k_ref.

% V_k_ref is [M x Q x nBins]. Permute to [M x nBins x Q] for the interpolation
Vf = permute(V_k_ref, [1, 3, 2]); 
Q = size(omega_atf, 1);

NFFT_IR = 2^nextpow2(size(RIR_SH_t_reverb,1));
NFFT_V = (size(Vf,2)-1)*2;
NFFT = max([NFFT_IR, NFFT_V, 2048]); % Ensure enough buffer space

RIR_SH_f = fft(RIR_SH_t_reverb, NFFT, 1);
RIR_SH_f(NFFT/2+2:end, :) = [];
nFreq = size(RIR_SH_f, 1);          

% Tikhonov Regularized Pseudo-Inverse (using the exact omega_atf grid)
ph_mirrored = 2*pi - omega_atf(:,2); 
Y_a = sh2(N_PW, omega_atf(:,1), ph_mirrored);
lambda = 1e-3; 
Yp_a = (Y_a' * Y_a + lambda * eye(size(Y_a,2))) \ Y_a';

% Exact FFT Interpolation for the Array Manifold
Vf_full = cat(2, Vf, conj(Vf(:, end-1:-1:2, :)));
vt_time = real(ifft(Vf_full, NFFT_V, 2)); 
vt_time = circshift(vt_time, NFFT_V/2, 2);
vt_padded = zeros(M, NFFT, Q);
vt_padded(:, 1:NFFT_V, :) = vt_time;
vt_padded = circshift(vt_padded, -1*NFFT_V/2, 2);
Vf_highres = fft(vt_padded, NFFT, 2);
Vf_interp = Vf_highres(:, 1:nFreq, :);

% Render the Reverb Mic Signals
p_f_reverb = zeros(nFreq, M);  
for i = 1:M
    Hnm_f = squeeze(Vf_interp(i,:,:)) * Yp_a;  
    for f = 1:nFreq
        p_f_reverb(f,i) = Hnm_f(f,:) * RIR_SH_f(f,:).';
    end
end

p_array_f_reverb = p_f_reverb;
p_array_f_reverb(end+1:NFFT, :) = 0;
p_array_t_reverb = ifft(p_array_f_reverb, "symmetric");


%% === 3. DIRECT PATH (SPATIAL DOMAIN HYBRID) ===
% We bypass the SH projection entirely to protect the inter-mic phase.

if direct_flag
    % A. Find the discrete DOA in the measured grid
    [~, az_t, el_t] = calculate_doa(arrayPos, sourcePos);
    idx_t = find_closest_doa(omega_atf(:,1:2), [el_t, az_t]);
    
    % B. Extract the raw measured ATF [M x nBins]
    V_raw_target = squeeze(V_k_ref(:, idx_t, :)); 
    
    % C. Convert to time-domain FIR filter
    nBins_atf = size(V_raw_target, 2);
    nFFT_atf = (nBins_atf - 1) * 2;
    V_raw_full = cat(2, V_raw_target, conj(V_raw_target(:, end-1:-1:2))); 
    h_direct_time = real(ifft(V_raw_full, nFFT_atf, 2)); % [M x taps]
    
    % D. Account for inherent measurement delay
    onset_idx = find(abs(h_direct_time(1,:)) > max(abs(h_direct_time(1,:)))*0.1, 1) - 1;
    if isempty(onset_idx), onset_idx = 0; end
    
    % E. Add physical room propagation delay
    target_delay_samples = round(param_direct.delay * fs_out);
    shift_samples = max(0, target_delay_samples - onset_idx);
    
    % F. Apply Distance Attenuation (1/r) and Source Gain
    h_direct_time = h_direct_time * param_direct.amp * src_gain;
    
    % G. Pad and Shift into the main Array buffer
    p_array_t_direct = zeros(NFFT, M);
    copy_len = min(nFFT_atf, NFFT - shift_samples);
    if copy_len > 0
        p_array_t_direct(shift_samples+1 : shift_samples+copy_len, :) = h_direct_time(:, 1:copy_len).';
    end
else
    p_array_t_direct = zeros(NFFT, M);
end

%% === 4. FINAL HYBRID MIX ===
p_array_t = p_array_t_direct + p_array_t_reverb(1:NFFT, :);

res_out.p_array_t  = p_array_t;
res_out.p_array_f  = fft(p_array_t, NFFT, 1);
res_out.RIR_SH_t   = RIR_SH_t_reverb; % Returning Reverb SH only for reference
res_out.T60        = T60;
res_out.T60_target = roomsetup.T60_target;
%res_out.Rc         = Rc;
res_out.DRR        = DRR;
res_out.src_gain   = src_gain;
res_out.fs         = fs_out;

if ~shutup
    fprintf('Finished Hybrid Spatial/SH RIR generation\n');
end
end