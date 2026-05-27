%% session version
clear; clc; close all

mouse_folders = dir(pwd);
mouse_folders = mouse_folders([mouse_folders.isdir]);
mouse_folders = mouse_folders(~ismember({mouse_folders.name},{'.','..'}));

%% ===== SETTINGS =====
win          = 15000;  
cue_idx      = 15000:18000;

common_axis = linspace(0,1,4);

% Fixed parameters for predictive simulation
reward = 1;          % reward magnitude
v0    = 0.72;         % naive starting value
alpha = 0.5;        % fixed learning rate

% Storage
all_cue  = [];
all_v    = [];
all_rpe  = [];

%% ===== LOOP OVER MICE =====
for m = 1:length(mouse_folders)
    
    mouse_path = fullfile(mouse_folders(m).folder, mouse_folders(m).name);
    files = dir(fullfile(mouse_path,'*_src*.mat'));
    
    % ===== SORT: naive first =====
    naive_idx  = find(contains({files.name}, '_N_'));
    expert_idx = find(contains({files.name}, '_E_'));
    file_order = [naive_idx, expert_idx];
    
    cue_sessions = [];
    n_sessions = 0;
    
    %% ===== LOOP OVER SESSIONS =====
    for i = 1:length(file_order)
        S = load(fullfile(files(file_order(i)).folder, files(file_order(i)).name));
        src = S.src;
        signal = detrend(src.signal);
        omitted_cue_times = src.omitted_light;
        
        if length(omitted_cue_times) < 5
            continue
        end
        
        trials = cutAroundEvent(omitted_cue_times, win, signal);
        
        cue_amp = mean(trials(:,cue_idx),2);
        cue_sessions = [cue_sessions; mean(cue_amp)];  % session average
        n_sessions = n_sessions + 1;
    end
    
    if n_sessions < 1
        continue
    end
    
    %% ===== PREDICTIVE RW SIMULATION =====
    V = v0;
    V_sess   = zeros(n_sessions,1);
    rpe_sess = zeros(n_sessions,1);
    
    for s = 1:n_sessions
        V_sess(s) = V;                   % value at cue
        rpe_sess(s) = reward - V;        % RPE at reward
        V = V + alpha * rpe_sess(s);     % update after reward
    end
    
    %% ===== INTERPOLATE TO COMMON AXIS =====
    trial_axis = linspace(0,1,n_sessions);
    
    cue_interp = interp1(trial_axis, cue_sessions, common_axis, 'linear', 'extrap');
    v_interp   = interp1(trial_axis, V_sess,    common_axis, 'linear', 'extrap');
    rpe_interp = interp1(trial_axis, rpe_sess, common_axis, 'linear', 'extrap');
    
    %% ===== STORE =====
    all_cue = [all_cue; cue_interp];
    all_v   = [all_v;   v_interp];
    all_rpe = [all_rpe; rpe_interp];
    
end

%% ===== PLOT =====
figure; hold on

mean_cue = mean(all_cue,1);
shadedErrorBar(common_axis, all_cue, {@mean, @(x) std(x)/sqrt(size(x,1))})

mean_v = mean(all_v,1);
mean_rpe = mean(all_rpe,1);
plot(common_axis, mean_v, 'r--', 'LineWidth', 2)
ylim([0 1.5])

xlabel('Normalized session progression')
ylabel('Signal')
pbaspect([1 1 1])
set(gcf, 'renderer', 'painters')