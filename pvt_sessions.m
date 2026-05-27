clear; clc; close all;

%% ================== SETTINGS ==================
win            = 15000;   % window size
baseline_idx   = 10000:15000;
response_idx   = 15000:18000;

files = dir(fullfile(pwd,'**','*_src*.mat'));
fprintf('Found %d sessions\n',length(files));

RESULTS = struct;
session_counter = 0;

%% ================== MAIN LOOP ==================
for f = 1:length(files) 

    S = load(fullfile(files(f).folder,files(f).name));
    src = S.src;
    signal = detrend(src.signal);

    session_counter = session_counter + 1;
    fprintf('Processing %d/%d\n',session_counter,length(files));

    %% ---- BUILD TRIAL MATRIX ----
    om  = [src.omitted_light(:)   zeros(length(src.omitted_light),1)];
    cor = [src.correct_light(:)   ones(length(src.correct_light),1)];
    inc = [src.incorrect_light(:) 2 * ones(length(src.incorrect_light),1)];
    pmr = [src.premature_poke(:)  3 * ones(length(src.premature_poke),1)];

    light = sortrows([om;cor;inc;pmr],1);

    trials = cutAroundEvent(light(:,1),win,signal);

    %% ============================================================
    %% TRIAL HISTORY (All outcomes following Omitted or Premature)
    %% ============================================================
    
    % outcome codes
    % 0 = Omitted
    % 1 = Correct
    % 2 = Incorrect
    % 3 = Premature
    
    prev = light(1:end-1,2);
    next = light(2:end,2);
    
    % Preallocate structure
    history_labels = {'omitted','correct','incorrect','premature'};
    trigger_labels = {'after_omitted','after_premature'};
    
    for trig = 1:2
        
        if trig == 1
            trigger_code = 0; % previous omitted
        else
            trigger_code = 3; % previous premature
        end
        
        for outcome = 0:3
            
            idx = (prev == trigger_code) & (next == outcome);
            
            if any(idx)
                extracted = trials(find(idx)+1,:);
            else
                extracted = [];
            end
            
            RESULTS.session(f).history.(trigger_labels{trig}).(history_labels{outcome+1}) = extracted;
            
        end
    end

    %% ============================================================
    %% 2) FIRST vs LAST THIRD (OMITTED ONLY)
    %% ============================================================

    om_idx = find(light(:,2)==0);
    om_trials = trials(om_idx,:);

    if size(om_trials,1) >= 6

        nTrials = size(om_trials,1);
        third   = floor(nTrials/3);

        first_trials = om_trials(1:third,:);
        last_trials  = om_trials(end-third+1:end,:);

        RESULTS.session(f).thirds.first = first_trials;
        RESULTS.session(f).thirds.last  = last_trials;
    else
        RESULTS.session(f).thirds.first = [];
        RESULTS.session(f).thirds.last  = [];
    end

    %% ============================================================
    %% 3) SNR FOR OMITTED TRIALS
    %% ============================================================

    snr = nan(size(om_trials,1),1);

    for i = 1:size(om_trials,1)
        base = om_trials(i,baseline_idx);
        resp = om_trials(i,response_idx);

        signal_amp = mean(resp);
        noise      = std(base);

        cur = om_trials(i,:) - mean(base);
        norm_response(i) = mean(cur(response_idx));

        snr(i) = signal_amp / noise;
    end

    RESULTS.session(f).snr.trial = snr;
    RESULTS.session(f).snr.mean  = nanmean(snr);
    RESULTS.session(f).snr.norm = norm_response;

    clear om_trials norm_response

    %% ============================================================
    %% 4) SPONTANEOUS TRANSIENT RATE (PER SESSION)
    %% ============================================================
    
    fs  = 1000;
    len = length(signal);
    
    % --- Get spontaneous mask ---
    spontaneous_mask = get_spontaneous_mask(src, len, fs);
    
    % --- Detect transients ---
    t = new_transient_detection(signal, fs);
    
    % --- Keep only spontaneous windows ---
    t_spont = t(spontaneous_mask == 1);
    
    % --- Compute rate (events per second) ---
    event_rate_spont = sum(~isnan(t_spont)) / (length(t_spont)/fs);
    
    %% --- Store ---
    RESULTS.session(f).spontaneous.mask        = spontaneous_mask;
    RESULTS.session(f).spontaneous.event_rate  = event_rate_spont;
    RESULTS.session(f).spontaneous.total_time  = length(t_spont)/fs;

end

fprintf('Done.\n');

save results_pvt_E RESULTS

%% ============================================================
%% POPULATION ANALYSIS
%% ============================================================

%% ---- TRIAL HISTORY PLOT ----
for trig = 1:2
    
    figure('Color','w');
    hold on
    
    for outcome = 1:4
        
        pooled = [];
        
        for f = 1:length(RESULTS.session)
            
            tmp = RESULTS.session(f).history.(trigger_labels{trig}).(history_labels{outcome});
            pooled = [pooled; tmp];
            
        end
        
        if ~isempty(pooled)
            plot(mean(pooled,1),'LineWidth',2);
        end
        
    end
    
    legend(history_labels,'Location','best')
    title(['Responses ' strrep(trigger_labels{trig},'_',' ')])
    xlabel('Time')
    ylabel('Signal')
    
end

%% ---- FIRST vs LAST THIRD ----

all_first = cell2mat(arrayfun(@(x) x.thirds.first', ...
    RESULTS.session, 'UniformOutput', false));
all_last  = cell2mat(arrayfun(@(x) x.thirds.last', ...
    RESULTS.session, 'UniformOutput', false));

all_first = all_first';
all_last  = all_last';

figure; hold on
plot(mean(all_first,1),'b','LineWidth',2)
plot(mean(all_last,1),'r','LineWidth',2)
legend('First third','Last third')
title('Learning / Session Progression')
xlabel('Time')
ylabel('Signal')

%% ---- SNR DISTRIBUTION ----

all_snr = cell2mat(arrayfun(@(x) x.snr.trial', ...
    RESULTS.session, 'UniformOutput', false));

figure
histogram(all_snr,30)
xlabel('SNR')
ylabel('Count')
title('Omitted Trial SNR Distribution')

fprintf('Mean population SNR = %.2f\n',mean(all_snr,'omitnan'));

%% rate

all_rates = arrayfun(@(x) x.spontaneous.event_rate, RESULTS.session);

figure
scatter(1:length(all_rates), all_rates, 'filled')
ylabel('Spontaneous transient rate (Hz)')
xlabel('Session')
title(sprintf('Mean = %.3f Hz', mean(all_rates)))

%%
function spontaneous = get_spontaneous_mask(src, len, fs)

% Creates binary mask of spontaneous task windows
% Definition:
% 5 sec before tone → light
% If premature → 5 sec before tone → premature poke

%% ---------------------------------------
% Collect all tone onsets
%% ---------------------------------------

tone_all = sort([ ...
    src.correct_tone(:); ...
    src.omitted_tone(:); ...
    src.premature_tone(:); ...
    src.incorrect_tone(:)]);

spontaneous = zeros(1,len);

pre_window = 5 * fs;

%% ---------------------------------------
% Loop trials
%% ---------------------------------------

for i = 1:length(tone_all)

    tone_t = round(tone_all(i));
    
    % ---------- Premature trial ----------
    if any(src.premature_tone == tone_t)
        
        poke_t = src.premature_poke( ...
            find(src.premature_poke > tone_t,1,'first'));
        
        if isempty(poke_t)
            continue
        end
        
        end_t = round(poke_t);
        
    % ---------- All other trials ----------
    else
        
        light_times = sort([ ...
            src.correct_light(:); ...
            src.omitted_light(:); ...
            src.incorrect_light(:)]);
        
        light_t = light_times( ...
            find(light_times > tone_t,1,'first'));
        
        if isempty(light_t)
            continue
        end
        
        end_t = round(light_t);
        
    end
    
    start_t = max(1, tone_t - pre_window);
    end_t   = min(len, end_t);
    
    spontaneous(start_t:end_t) = 1;
    
end

end