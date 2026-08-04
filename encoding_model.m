clear, clc
fs = 1000;
d_fs = 50;
ds_f = fs / d_fs;

%% ---------------- USER INPUT ----------------
alpha  = 0.1;                         % elastic net mix
lambda = logspace(-4,-2,8);          % regularization grid
n_blocks = 6;

D = dir;
D = D(~ismember({D.name}, {'.', '..'}));
D = D([D(:).isdir]);

results = struct();
sess = 1;

%% iterate through folders
for k = 1:numel(D)
    currD = D(k).name; % get the current subdirectory name
    cd(currD)          % change the directory

    fprintf(1, 'Now reading %s\n', currD);

    files = dir('*.mat');
    for i = 1:numel(files)
        load(files(i).name)
        
        signal = src.signal;

        onsets = glm_onsets(src, (length(signal)));

        out    = nan(size(onsets, 1), ceil(length(signal) / ds_f));
        for j = 1:size(onsets, 1)
            out(j, :) = binvec(onsets(j, :), ds_f, 'max');
        end

        win = gausswin(d_fs*0.1);  
        win = win ./ sum(win);
        signal = resample(signal, d_fs, fs);
        signal = conv(signal, win, 'same');

        %% ---------------- DATA ----------------
        y = single(signal(:));
        N = length(y);

        predictor_names = {'tone','light','poke','pellet'};
        p = numel(predictor_names);
        
        X0 = single(out');

        %% ---------------- TIME-LAGGED DESIGN ----------------
        fprintf('Building time-lagged design matrix with predictor-specific windows...\n')
        
        % ----- Define predictor groups -----
        light_idx  = find(contains(predictor_names,'light'));
        poke_idx   = find(contains(predictor_names,'poke'));
        reward_idx = find(contains(predictor_names,'pellet'));   % adjust name if needed
        
        % ----- Define windows (in seconds) -----
        % Using d_fs (downsampled sampling rate)
        
        light_T1  = round(d_fs * 0);   % 0.5 s before
        light_T2  = round(d_fs * 5.0);   % 3 s after
        
        poke_T1   = round(d_fs * 1.0);   % 0.5 s before
        poke_T2   = round(d_fs * 3.0);   % 3 s after
        
        reward_T1 = round(d_fs * 1.0);   % minimal pre
        reward_T2 = round(d_fs * 5.0);   % long post window
        
        lag_step = 1;
        
        X = sparse(N,0);   % we'll concatenate blocks
        col_tracker = [];
        
        for g = 1:p
        
            xg = X0(:,g);
        
            % ----- Assign window depending on predictor -----
            if ismember(g, light_idx)
                T1_g = light_T1;
                T2_g = light_T2;
        
            elseif ismember(g, poke_idx)
                T1_g = poke_T1;
                T2_g = poke_T2;
        
            elseif ismember(g, reward_idx)
                T1_g = reward_T1;
                T2_g = reward_T2;
        
            else
                % default window (if any other predictors exist)
                T1_g = round(d_fs * 0);
                T2_g = round(d_fs * 2);
            end
        
            lags_g = -T1_g:lag_step:T2_g;
            keep_lags{g} = lags_g;
            nL_g   = numel(lags_g);
        
            Xg = sparse(N, nL_g);
        
            for l = 1:nL_g
                lag = lags_g(l);
        
                if lag > 0
                    Xg(lag+1:end,l) = xg(1:end-lag);
                elseif lag < 0
                    Xg(1:end+lag,l) = xg(1-lag:end);
                else
                    Xg(:,l) = xg;
                end
            end
        
            X = [X Xg];   % concatenate
            col_tracker = [col_tracker; repmat(g,nL_g,1)];
        end
        
        %% ---------------- VALID INDICES ----------------
        valid = sum(X~=0,2) > 0;

        X = X(valid,:);
        y = y(valid);

        N = length(y);
        
        %% ---------------- TIME SERIES CV SETUP ----------------
        
        % divide data into contiguous blocks
        edges = round(linspace(1, N+1, n_blocks+1));
        
        n_cv = n_blocks - 2;
        
        % storage
        beta_folds = zeros(size(X, 2), n_cv, 'single');
        R2_folds   = zeros(n_cv, 1);
        R2_reduced = zeros(p, n_cv);

        
        %% ---------------- CV LOOP ----------------
        for f = 1:n_cv
        
            fprintf('Fold %d/%d\n',f,n_cv)
    
            % -------------------------
            % expanding window split
            % -------------------------
         
            % Train on blocks 1:(f+1)
            train_end = edges(f+2)-1;
        
            % Test on block (f+2)
            test_start = edges(f+2);
            test_end   = edges(f+3)-1;
   
            tr = false(N,1);
            te = false(N,1);
        
            tr(1:train_end) = true;
            te(test_start:test_end) = true;
        
        
            Xt  = single(full(X(tr,:)));
            Xte = single(full(X(te,:)));
        
            yt  = y(tr);
            yte = y(te);

            %% ---- Elastic Net ----
            [B,Fit] = lasso(Xt, yt, ...
                'Alpha', alpha, ...
                'Lambda', lambda, ...
                'Standardize', true, ...
                'CV', 5);
        
            idx = Fit.IndexMinMSE;
            lambda_opt = Fit.Lambda(idx);
        
            beta = B(:,idx);
            b0   = Fit.Intercept(idx);
        
            beta_folds(:,f) = beta;
        
            %% ---- Full model prediction ----
            yhat = Xte*beta + b0;
        
            SSres = sum((yte - yhat).^2);
            SStot = sum((yte - mean(yte)).^2);

            min_SStot = eps;

            if SStot < min_SStot
                R2_folds(f) = NaN;
            else
                R2_folds(f) = 1 - SSres/SStot;
            end
                
            %% ---- Leave-one-out contribution ----
            for pi = 1:p
        
                cols = col_tracker ~= pi;
        
                Xtr_red = Xt(:,cols);
                Xte_red = Xte(:,cols);
        
                [B2,F2] = lasso(Xtr_red, yt, ...
                    'Alpha', alpha, ...
                    'Lambda', lambda_opt, ...
                    'Standardize', true);
        
                beta2 = B2;
                b02   = F2.Intercept;
                        
                yhat2 = Xte_red*beta2 + b02;
        
                SSres2 = sum((yte - yhat2).^2);
                if SStot < min_SStot
                    R2_reduced(pi,f) = NaN;
                else
                    R2_reduced(pi,f) = 1 - SSres2/SStot;
                end
        
            end
        end

        %% ---------------- SHUFFLE MODEL ----------------
        % fprintf('Shuffling model...\n')
        % 
        % n_iter = 50;
        % R2_shuffle = nan(n_iter,1);
        % 
        % for curr_boot = 1:n_iter
        % 
        %     % shift by at least 15 s
        %     min_shift = 15 * d_fs;
        %     shift = randi([min_shift N-min_shift]);
        % 
        %     y_shuff = circshift(y, shift);
        % 
        %     R2_tmp = nan(n_cv,1);
        % 
        %     % ---------- SAME CV LOOP ----------
        %     for f = 1:n_cv
        % 
        %         train_end = edges(f+2)-1;
        % 
        %         test_start = edges(f+2);
        %         test_end   = edges(f+3)-1;
        % 
        %         tr = false(N,1);
        %         te = false(N,1);
        % 
        %         tr(1:train_end) = true;
        %         te(test_start:test_end) = true;
        % 
        %         Xt  = single(full(X(tr,:)));
        %         Xte = single(full(X(te,:)));
        % 
        %         yt  = y_shuff(tr);
        %         yte = y_shuff(te);
        % 
        %         [B,Fit] = lasso(Xt,yt,...
        %             'Alpha',alpha,...
        %             'Lambda',lambda,...
        %             'Standardize',true,...
        %             'CV',5);
        % 
        %         idx = Fit.IndexMinMSE;
        % 
        %         beta = B(:,idx);
        %         b0   = Fit.Intercept(idx);
        % 
        %         yhat = Xte*beta + b0;
        % 
        %         SSres = sum((yte-yhat).^2);
        %         SStot = sum((yte-mean(yte)).^2);
        % 
        %         if SStot > eps
        %             R2_tmp(f) = 1 - SSres/SStot;
        %         end
        %     end
        % 
        %     R2_shuffle(curr_boot) = mean(R2_tmp,'omitnan');
        % 
        % end
        % 
        % results(sess).R2_shuffle = R2_shuffle;

        %% ---------------- SAVE SESSION RESULT ----------------

        results(sess).mouse = k;
        results(sess).session = files(i).name;

        % performance
        results(sess).R2 = mean(R2_folds);
        results(sess).R2_folds = R2_folds;

        % kernels
        results(sess).beta = mean(beta_folds,2);
        results(sess).beta_folds = beta_folds;

        %% ---------------- CONTRIBUTION ----------------
        
        R2_full = mean(R2_folds);
        
        delta_R2 = zeros(p,1);
        contrib = zeros(p,1);
        
        for pi = 1:p
        
            R2_loo = mean(R2_reduced(pi,:));
        
            delta_R2(pi) = R2_full - R2_loo;
        
            contrib(pi) = delta_R2(pi) / R2_full;
        
        end
        
        results(sess).delta_R2 = delta_R2;
        results(sess).contrib = mean(contrib,2);
        results(sess).contrib_folds = contrib;
        results(sess).col_tracker = col_tracker;

        % metadata
        results(sess).predictor_names = predictor_names;
        results(sess).keep_lags = keep_lags;

        sess = sess + 1;
    end

    cd('..')
end

%% ---------------- AVERAGE WITHIN MOUSE ----------------

mouse_ids = unique([results.mouse]);

mouse_results = struct();

for m = 1:length(mouse_ids)

    idx = [results.mouse] == mouse_ids(m);

    mouse_results(m).mouse = mouse_ids(m);

    % average session R2
    mouse_results(m).R2 = mean([results(idx).R2]);

    % average kernels
    beta_all = cat(2,results(idx).beta);
    mouse_results(m).beta = mean(beta_all,2);

    % average contributions
    contrib_all = cat(2,results(idx).contrib);
    mouse_results(m).contrib = mean(contrib_all,2);

    delta_all = cat(2,results(idx).delta_R2);
    mouse_results(m).delta_R2 = mean(delta_all,2);

    % keep number of sessions
    mouse_results(m).n_sessions = sum(idx);

end

%% Group R2

R2_mouse = [mouse_results.R2];

figure

bar(mean(R2_mouse))
hold on

errorbar(1,...
    mean(R2_mouse),...
    std(R2_mouse)/sqrt(length(R2_mouse)),...
    'k',...
    'LineWidth',2)

ylabel('Cross-validated R^2')
title('Model performance across mice')

box off

%% Group contribution

contrib_mouse = cat(2,results.delta_R2);

figure

bar(mean(contrib_mouse,2))

hold on

errorbar(1:p,...
        mean(contrib_mouse,2),...
    std(contrib_mouse,0,2)/sqrt(size(contrib_mouse,2)),...
    'k',...
    'LineStyle','none')

set(gca,...
    'XTick',1:p,...
    'XTickLabel',predictor_names)

ylabel('\DeltaR^2')
title('Predictor contribution across session')
ylim([-0.05 0.25])

box off

%% Group kernels

beta_mouse = cat(2,mouse_results.beta);

% ---------------- KERNEL EXTRACTION ----------------

which_pred = zeros(length(col_tracker),1);

for i = 1:p
    which_pred(col_tracker==i) = i;
end

figure;
set(gcf,'Units','normalized','OuterPosition',[0 0 .25 .8])

for i = 1:p

    subplot(p,1,i)

    % get indices for this predictor
    idx = which_pred==i;

    beta = beta_mouse(idx,:);

    plot(keep_lags{i}/d_fs,...
        mean(beta,2),...
        'LineWidth',2)

    hold on

    sem = std(beta,0,2)/sqrt(size(beta,2));

    x = keep_lags{i}/d_fs;

    fill([x fliplr(x)],...
        [mean(beta,2)'+sem' ...
        fliplr(mean(beta,2)'-sem')],...
        'k',...
        'FaceAlpha',0.2,...
        'EdgeColor','none')

    ylabel(predictor_names{i})

    box off

end

xlabel('Lag (s)')
sgtitle('Population response kernels')

%%
save 5s_results results, save 5s_mouse_results mouse_results

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% END SCRIPT
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function pred = glm_onsets(times, len)
    tone = sort([times.correct_tone; times.omitted_tone; ...
                             times.premature_tone; times.incorrect_tone]);

    light = sort([times.correct_light; times.omitted_light; ...
                             times.incorrect_light]);
    poke = sort([times.correct_poke; times.premature_poke; ...
                             times.incorrect_poke]);
    pellet = times.pellet_ret;

    pred = zeros(4, len);
    pred(1, floor(tone))   = 1;
    pred(2, floor(light))  = 1;
    pred(3, floor(poke))   = 1;
    pred(4, floor(pellet)) = 1;
end