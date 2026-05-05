function res_out = room_auralisation_v4(roomsetup,arraysetup,simType)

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
c = roomsetup.c;
M = arraysetup.M;
if isfield(roomsetup, 'src_gain')
    src_gain = roomsetup.src_gain;
else
    src_gain = 1.0; 
end

switch simType
    case 'MCRoomSim'
    Room = SetupRoom('Dim', roomDim, ...
                     'Freq', freq_bands, ...
                     'Absorption', (1- R.^2) * ones(6, 6), ...
                     'Scattering', S * ones(6, 6)); 
    
    Sources   = AddSource('Location', sourcePos, 'Type', sig_gender);
    Receivers = AddReceiver('Location', arrayPos, 'Type', 'sphharm', 'MaxOrder', N_PW, 'ComplexSH', false);
    Options   = MCRoomSimOptions('Fs', roomsim_fs,'Verbose',~shutup,'SimDirect',direct_flag,'SimSpec',specular_flag,'SimDiff',diffuese_flag,'SoundSpeed',c);
    RIR_SH_t  = RunMCRoomSim(Sources, Receivers, Room, Options);
    
    Options         = MCRoomSimOptions('Fs', roomsim_fs,'Verbose',~shutup,'SimDirect',true,'SimSpec',false,'SimDiff',false,'SoundSpeed',c); 
    RIR_SH_t_direct = RunMCRoomSim(Sources, Receivers, Room, Options);
    
    P = MCRoomPerm(N_PW)';
    C = SHc2r(N_PW)';
    RIR_SH_t = (C * P * RIR_SH_t.').';
    RIR_SH_t_direct = (C * P * RIR_SH_t_direct.').';

    DRR = RoomParams.DRR(RIR_SH_t(:,1), RIR_SH_t_direct(:,1), "outputType", "dB");
    T60 = RoomParams.T60(RIR_SH_t(:,1), roomsim_fs);
    Rc  = RoomParams.critical_distance_diffuse(roomDim, 1-R);
    if ~shutup
        PlotSimSetup(Sources,Receivers,Room)
    end
    clear P C

    case 'Tom'
        refCoef = R;
        N_INFTY = N_PW;
        Anechoic = ~(diffuese_flag || specular_flag);
        [RIR_SH_t, tmp1,tmp2] = image_method.calc_rir(roomsim_fs, roomDim, sourcePos, arrayPos, refCoef, {"max_reflection_order",50,"angle_dependence",true,"zero_first_delay",false}, {"array_type", "anm", "N", N_INFTY},Anechoic);

        DRR = tmp2.DRR;
        T60 = tmp2.T60;
        Rc  = tmp2.rd;
end

% Apply Source Gain
RIR_SH_t = RIR_SH_t * src_gain;

if fs_out ~= roomsim_fs
    gComDiv = gcd(roomsim_fs, fs_out);
    p = double(fs_out / gComDiv);
    q = double(roomsim_fs / gComDiv);
    RIR_SH_t  = resample(RIR_SH_t, p, q);
end

if diffuese_flag || specular_flag
    t_vec = (1:size(RIR_SH_t,1))*(1/fs_out);
    [~,min_idx] = min(abs(t_vec - T60));
    RIR_SH_t = RIR_SH_t(1:min_idx,:);
end

% Spherical coordinates of direct sound 
direct_sound_rel_cart = sourcePos - arrayPos;
[th0, ph0, r0]=c2s(direct_sound_rel_cart(1), direct_sound_rel_cart(2), direct_sound_rel_cart(3));
ph0 = mod(ph0, 2*pi);
direct_sound_rel_sph = [r0, th0, ph0];

if ~shutup
    disp(['Source position: (r,th,ph) = (' num2str(direct_sound_rel_sph(1),'%.2f') ','...
        num2str(direct_sound_rel_sph(2)*180/pi,'%.2f') ','...
        num2str(direct_sound_rel_sph(3)*180/pi,'%.2f') ')']);
    fprintf('MCRoomSim T60 = %.2f sec\n', T60);
    fprintf('MCRoomSim DRR = %.2f \n', DRR);
end

%% === ENCODING THE SH RIRS INTO MICROPHONE SIGNALS ===
if ~shutup
    fprintf('Start calculating array measurements (frequency domain)\n');
end

% Check if we passed the actual ARIA Reference ATF from Stage 1
if isfield(arraysetup, 'ref_ATF_time')
    if ~shutup, fprintf('-> Using Measured Reference ATF (ARIA)\n'); end
    
    % 1. Extract measured ATF logic
    Vt_raw = arraysetup.ref_ATF_time; % [samples x directions x mics]
    fs_atf = arraysetup.fs_atf;       % Native sampling rate of the ATF
    omega_bsm = [arraysetup.ref_ATF_grid, ones(size(arraysetup.ref_ATF_grid,1), 1)];
    
    % Permute to [samples x mics x directions] for efficient resampling
    % resample() operates along the first dimension.
    vt_resample_prep = permute(Vt_raw, [1, 3, 2]); 
    
    % --- CRITICAL FIX: Resample the ATF to match the pipeline ---
    if fs_atf ~= fs_out
        if ~shutup, fprintf('   -> Resampling ATF from %d Hz to %d Hz...\n', fs_atf, fs_out); end
        gComDiv_atf = gcd(fs_atf, fs_out);
        p_atf = double(fs_out / gComDiv_atf);
        q_atf = double(fs_atf / gComDiv_atf);
        
        % Resample the time-domain ATF
        vt_resample_prep = resample(vt_resample_prep, p_atf, q_atf);
    end
    
    % Permute back to the required [mics x samples x directions] layout
    vt_time = permute(vt_resample_prep, [2, 1, 3]);
    
    N_samples_atf = size(vt_time, 2);
    I = size(vt_time, 1);
    Q = size(vt_time, 3);
    
    % Determine massive NFFT to match Room RIR
    NFFT_IR = 2^nextpow2(size(RIR_SH_t,1));
    NFFT = max(NFFT_IR, 2^nextpow2(N_samples_atf));
    
    % 2. Zero-pad the time-domain ATF perfectly to match RIR
    vt_padded = zeros(I, NFFT, Q);
    vt_padded(:, 1:N_samples_atf, :) = vt_time;

    % 3. Transform to ultra-high-res frequency domain
    Vf_highres = fft(vt_padded, NFFT, 2);
    
    % 4. Match positive frequency bins to RIR
    RIR_SH_f = fft(RIR_SH_t, NFFT, 1);
    RIR_SH_f(NFFT/2+2:end,:) = []; % keep only positive freqs
    nFreq = size(RIR_SH_f, 1);
    
    Vf = Vf_highres(:, 1:nFreq, :);

else
    % Fallback: Analytical Rigid Sphere Model (Original Logic)
    if ~shutup, fprintf('-> Using Analytical Rigid Sphere ATF\n'); end
    
    f_cut_magLS = 1.5e3;
    at = arraysetup.arrayType;
    nfft_bsm = 512;
    filt_len = nfft_bsm / fs_out;
    
    BSMobj    = setup_BSM_object(M,at,0,fs_out,filt_len,4,N_PW,f_cut_magLS,0);
    omega_bsm = [BSMobj.th_BSMgrid_vec,BSMobj.ph_BSMgrid_vec,ones(size(BSMobj.ph_BSMgrid_vec))];

    [Vf_orig, ~] = get_me_some_V(BSMobj,omega_bsm);
    Vf_orig      = permute(Vf_orig,[1,3,2]);

    NFFT_IR = 2^nextpow2(size(RIR_SH_t,1));
    NFFT_V  = (size(Vf_orig,2)-1)*2;
    NFFT    = max(NFFT_IR,NFFT_V);
    
    RIR_SH_f = fft(RIR_SH_t, NFFT, 1);
    RIR_SH_f(NFFT/2+2:end,:) = [];
    nFreq = size(RIR_SH_f, 1);

    % Exact FFT Interpolation
    Vf_full = cat(2, Vf_orig, conj(Vf_orig(:, end-1:-1:2, :)));
    vt_time = real(ifft(Vf_full, NFFT_V, 2)); 
    vt_time = circshift(vt_time,NFFT_V/2,2);
    
    I = size(Vf_orig, 1);
    Q = size(Vf_orig, 3);
    
    vt_padded = zeros(I, NFFT, Q);
    vt_padded(:, 1:NFFT_V, :) = vt_time;
    vt_padded = circshift(vt_padded,-1*NFFT_V/2,2);

    Vf_highres = fft(vt_padded, NFFT, 2);
    Vf = Vf_highres(:, 1:nFreq, :);
end


%% === APPLY SH MATRIX AND RENDER ===

% --- FIX THE LEFT/RIGHT MIRROR ---
% Invert the Azimuth to align the SH basis with the Room Simulator's handedness
ph_mirrored = 2*pi - omega_bsm(:,2); 
Y_a = sh2(N_PW, omega_bsm(:,1), ph_mirrored);
%Y_a = sh2(N_PW, omega_bsm(:,1), omega_bsm(:,2));


% --------------------------------
%Yp_a = pinv(Y_a);  % size (Q x (N+1)^2)

% DIAGNOSTIC FIX: Regularized Pseudo-Inverse
lambda = 1e-3; % Small damping factor to prevent singular value explosion
Yp_a = (Y_a' * Y_a + lambda * eye(size(Y_a,2))) \ Y_a';

p_f = zeros(nFreq, I);  

% Apply decoding matrix
for i = 1:I
    % Compute Hnm_f (Freq x SH components)
    Hnm_f = squeeze(Vf(i,:,:)) * Yp_a;  
    for f = 1:nFreq
        p_f(f,i) = Hnm_f(f,:) * RIR_SH_f(f,:).';
    end
end

% Reconstruct array time-domain signals
p_array_f = p_f;
p_array_f(end+1:NFFT, :) = 0;
p_array_t = ifft(p_array_f, "symmetric");
p_array_f = p_f; %use only positive bins

res_out.p_array_t = p_array_t;
res_out.p_array_f = p_array_f;
res_out.RIR_SH_t = RIR_SH_t;
res_out.T60 = T60;
res_out.T60_target = roomsetup.T60_target;
res_out.Rc = Rc;
res_out.DRR = DRR;
res_out.src_gain  = src_gain;
res_out.fs = fs_out;

if ~shutup
    fprintf('Finished calculating array measurements.\n');
end