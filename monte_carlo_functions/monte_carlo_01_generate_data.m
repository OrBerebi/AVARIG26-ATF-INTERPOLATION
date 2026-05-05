function monte_carlo_01_generate_data(base_path, drr_val, fov_cond, room_types, target_counts, data_dir, scenarios_file, arraysetup)
    % Optimized with Smart Caching & Randomized Sampling.
    % Now safely inherits arraysetup from the main control panel.

    timit_root = "/Users/orberebi/Documents/work/datasets/converted_TIMIT/";

    % Simulation Parameters
    pct_to_run = 0.05; 
    sim_table_params.N_mc_per_config = 25;
    sim_table_params.base_path = base_path;
    sim_table_params.timit_root = timit_root;
    sim_table_params.room_types = room_types; 
    sim_table_params.target_counts = target_counts;
    
    % Condition Logic
    sim_table_params.fov_condition = fov_cond; 
    sim_table_params.snr_range = [18, 20];   
    
    if drr_val == 999 % Infinity DRR
        sim_table_params.diffuese_flag = false;
        sim_table_params.specular_flag = false; 
        sim_table_params.drr_range = [5, 7]; 
    else
        sim_table_params.diffuese_flag = true; 
        sim_table_params.specular_flag = true; 
        sim_table_params.drr_range = [drr_val - 1, drr_val + 1]; 
    end

    fprintf('\n=== STEP 1: Loading ARIA Reference ATF ===\n');

    % --- NEW: Load the True Reference ATF to feed the Hybrid Room Simulator ---
    atf_path = fullfile(base_path, 'ATF', 'atfs_upsampled.mat');
    arraysetup.ATFpath = base_path + "/ATF/atfs_upsampled.mat";
    if isfile(atf_path)
        tmp_load = load(atf_path);
        ATF = tmp_load.atfs_upsampled;
        
        % Resample if necessary to match the centralized fs_proc
        if ATF.fs ~= arraysetup.fs
            fprintf('Stage 1: Resampling True Reference ATF from %d Hz to %d Hz...\n', ATF.fs, arraysetup.fs);
            [p, q] = rat(arraysetup.fs / ATF.fs);
            ATF.data.reference.atf = resample(ATF.data.reference.atf, p, q);
            ATF.fs = arraysetup.fs;
        end
        
        % --- FIX: Convert to Frequency Domain [M x Q x nBins] for the Hybrid Simulator ---
        nFFT_atf = 1024;
        tmp_ref = ATF.data.reference.atf; % [samples x directions x mics]
        if size(tmp_ref,1) < nFFT_atf
            tmp_ref = [tmp_ref; zeros(nFFT_atf - size(tmp_ref,1), size(tmp_ref,2), size(tmp_ref,3))];
        end
        
        % Permute to [Mics x Directions x Time] then FFT
        V_k_ref_full = fft(permute(tmp_ref, [3, 2, 1]), nFFT_atf, 3);
        
        % Package the true reference measurements into arraysetup
        arraysetup.V_k_ref   = V_k_ref_full(:,:,1:nFFT_atf/2+1); 
        arraysetup.omega_atf = [ATF.target_grid.theta.', ATF.target_grid.phi.'];
        arraysetup.fs_atf    = ATF.fs;
        
        fprintf('Loaded and formatted Reference ATF successfully.\n');
    else
        warning('Could not find atfs_upsampled.mat at %s. Ensure the path is correct!', atf_path);
    end

    fprintf('\n=== STEP 2: Generating Simulation Table ===\n');
    generate_simulation_table_specular_mc_v2(sim_table_params, scenarios_file); 

    fprintf('\n=== STEP 3: Execution Loop (Save-As-You-Go) ===\n');
    load(scenarios_file, 'scenarioTable');

    if ~exist(data_dir, 'dir'), mkdir(data_dir); end

    N_total = height(scenarioTable);
    N_exec  = ceil(pct_to_run * N_total);
    indices_to_run = sort(randperm(N_total, N_exec));

    babble_dir = fullfile(data_dir, 'babble_base');
    if ~exist(babble_dir, 'dir'), mkdir(babble_dir); end

    for k = 1:length(indices_to_run)
        idx = indices_to_run(k);
        row = scenarioTable(idx, :);
        
        scene_filename = fullfile(data_dir, sprintf('scene_%04d.mat', idx));
        if isfile(scene_filename)
            continue;
        end

        room_type_str = char(row.RoomType);
        roomsetup = setup_room_params(room_type_str, sim_table_params.diffuese_flag, sim_table_params.specular_flag);
        
        % FIX: Force roomsetup to respect our centralized sample rate!
        roomsetup.fs = arraysetup.fs; 
        
        scene_data = struct();
        scene_data.ID = row.ID;
        scene_data.Room = row.RoomType;
        
        % FIX: Cache name now includes M so 6-mic and 7-mic babbles don't overwrite/collide!
        babble_file = fullfile(babble_dir, sprintf('babble_%s_M%d.mat', room_type_str, arraysetup.M));
        
        if isfile(babble_file)
            cached = load(babble_file, 'base_babble_rir');
            base_babble_rir = cached.base_babble_rir;
        else
            if iscell(row.BabblePos), b_pos = row.BabblePos{1}; else, b_pos = row.BabblePos; end
            roomsetup.sourcePos = b_pos;
            roomsetup.src_gain  = 1.0; 
            % Passed the Raw ATF and Angles to the Hybrid Simulator
            base_babble_rir = room_auralisation_v4(roomsetup, arraysetup, 'Tom', arraysetup.V_k_ref, arraysetup.omega_atf);
            save(babble_file, 'base_babble_rir');
        end
        
        scene_data.Babble_RIR = base_babble_rir;
        scene_data.Babble_RIR.p_array_t = base_babble_rir.p_array_t * row.BabbleGain;
        scene_data.Babble_RIR.RIR_SH_t  = base_babble_rir.RIR_SH_t * row.BabbleGain; 
        scene_data.Babble_RIR.src_gain  = row.BabbleGain; 
        
        clear base_babble_rir cached; 
        
        if iscell(row.TargetPositions), t_pos_mat = row.TargetPositions{1}; else, t_pos_mat = row.TargetPositions; end
        if iscell(row.TargetGains),     t_gains   = row.TargetGains{1};     else, t_gains   = row.TargetGains;     end
        
        scene_data.Target_RIRs = cell(row.NumTargets, 1);
        for t = 1:row.NumTargets
            roomsetup.sourcePos = t_pos_mat(t, :);
            roomsetup.src_gain  = t_gains(t); 
            % Passed the Raw ATF and Angles to the Hybrid Simulator
            scene_data.Target_RIRs{t} = room_auralisation_v4(roomsetup, arraysetup, 'Tom', arraysetup.V_k_ref, arraysetup.omega_atf);
        end
        scene_data.arrayPos = roomsetup.arrayPos;
        scene_data.T60 = roomsetup.T60_target;

        save(scene_filename, 'scene_data', '-v7.3');
        clear scene_data; 
        
        fprintf('Processed Scene %d/%d (Index %d)\n', k, N_exec, idx);
    end
end