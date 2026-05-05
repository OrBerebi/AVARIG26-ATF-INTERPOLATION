

clc
clear

load('/Users/orberebi/Documents/GitHub/AVARIG26-ATF-INTERPOLATION/ATF/config.mat')
Omega = config.omega_Q.dense;
BSMobj.N_PW = config.sh_order;
BSMobj.r_array = config.r_mics;
BSMobj.c = double(config.c);
BSMobj.n_mic = size(config.omega_M,1);
BSMobj.normSV = false;
BSMobj.sphereType = 'rigid';
BSMobj.freqs_sig = config.freqs.';
BSMobj.freqs_sig(1) = BSMobj.freqs_sig(2)/4;
BSMobj.arrayTypeTxt = 'semi_circ';
BSMobj.th_array = config.omega_M(:,1).';
BSMobj.ph_array = config.omega_M(:,2).';
BSMobj.fs = config.fs;
[V_k, ~] = get_me_some_V(BSMobj,Omega);


% Inputs: 
% V_k: [mics x dense_grid x positive_freq_bins]
% BSMobj.r_array: Radius of the array in meters
% BSMobj.c: Speed of sound in m/s
% fs: Sampling frequency in Hz

% 1. Calculate physical constants
n_bins = size(V_k, 3);
nFFT = 2 * (n_bins - 1);
fs = BSMobj.fs; % Example fs from your setup

% Max propagation delay from sphere center to surface (in samples)
% This represents the "pre-arrival" time for the front microphones
n_prop = ceil((BSMobj.r_array / BSMobj.c) * fs);

% 2. Verify safety of nFFT
if n_prop > (nFFT / 2)
    warning('nFFT is too small! Earliest arrivals will wrap around.');
end

% 3. Perform IFFT
V_t = ifft(V_k, nFFT, 3, 'symmetric');


% 5. Onset-aligned version
% If you wanted the EARLIEST arrival of the front-most mic to be at nFFT/4:
smart_shift = (nFFT/4) + n_prop;
%smart_shift = n_prop;
V_t_aligned = circshift(V_t, smart_shift, 3);

figure
plot(squeeze(V_t(:,100,:)).')

% V_t is now [mics x dense_grid x nFFT]