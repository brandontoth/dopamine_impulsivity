%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Sparse LME-style Photometry Model with Elastic Net + CV + LOO contribution
% FULL STABLE VERSION (memory-safe)
%
% Implements:
% - Time-lagged design matrix
% - Fixed effects (behavior)
% - Random effects (mouse ID)
% - Elastic net (lasso) regression
% - 10-fold CV
% - Leave-one-out predictor contribution
% - Per-fold storage for plotting
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear, clc, close all
fs = 1000;
d_fs = 50;
ds_f = fs / d_fs;

fp = [];
id = [];
beh.tone    = [];
beh.light   = [];
beh.poke    = [];
beh.pellet  = [];

D = dir;
D = D(~ismember({D.name}, {'.', '..'}));
D = D([D(:).isdir]);
D = D(1:5);

% iterate through folders
for k = 1:numel(D)
    currD = D(k).name; % get the current subdirectory name
    cd(currD)          % change the directory

    fprintf(1, 'Now reading %s\n', currD);

    files = dir('*.mat');
    for i = 1:numel(files)
        load(files(i).name)
        
        idx = src;
        signal = src.signal;

        onsets = glm_onsets(src, (length(signal)));

        out    = nan(size(onsets, 1), ceil(length(signal) / ds_f));
        for j = 1:size(onsets, 1)
            out(j, :) = binvec(onsets(j, :), ds_f);
        end

        win = gausswin(d_fs*2);  
        win = win ./ sum(win);
        signal = resample(signal, d_fs, fs);
        signal = conv(signal, win, 'same');
        
        fp = [fp signal];
        id = [id repelem(k, length(signal))];
        beh.tone   = [beh.tone   out(1,:)];
        beh.light  = [beh.light  out(2,:)];
        beh.poke   = [beh.poke   out(3,:)];
        beh.pellet = [beh.pellet out(4,:)];
    end
    cd('..')
end

%% ---------------- USER INPUT ----------------
alpha = 0.1;                         % elastic net mix
lambda = logspace(-4,-2,8);          % regularization grid
n_folds = 10;

%% ---------------- DATA ----------------
% REQUIRED VARIABLES (Nx1 vectors, concatenated across all mice/sessions)
% y_raw
% mouse
% beh.active_np, beh.inactive_np, beh.reward, beh.mag_entry, beh.FR, beh.ITI
y_raw = fp;
mouse = id;

predictor_names = fieldnames(beh);
p = numel(predictor_names);

%% ---------------- BUILD BASE X ----------------
N = length(y_raw);
X0 = zeros(N,p,'single');
for i = 1:p
    X0(:,i) = single(beh.(predictor_names{i}));
end

y = single(y_raw(:));
mouse = mouse(:);

%% ---------------- RANDOM EFFECT MATRIX Z ----------------
mouse_ids = unique(mouse);
m = numel(mouse_ids);
Z = sparse(N,m);
for i = 1:m
    Z(mouse==mouse_ids(i),i) = 1;
end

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

lag_step = 5;

X = sparse(N,0);   % we'll concatenate blocks
col_tracker = [];

for i = 1:p

    xi = X0(:,i);

    % ----- Assign window depending on predictor -----
    if ismember(i, light_idx)
        T1_i = light_T1;
        T2_i = light_T2;

    elseif ismember(i, poke_idx)
        T1_i = poke_T1;
        T2_i = poke_T2;

    elseif ismember(i, reward_idx)
        T1_i = reward_T1;
        T2_i = reward_T2;

    else
        % default window (if any other predictors exist)
        T1_i = round(d_fs * 0);
        T2_i = round(d_fs * 2);
    end

    lags_i = -T1_i:lag_step:T2_i;
    keep_lags{i} = lags_i;
    nL_i   = numel(lags_i);

    Xi = sparse(N, nL_i);

    for l = 1:nL_i
        lag = lags_i(l);

        if lag > 0
            Xi(lag+1:end,l) = xi(1:end-lag);
        elseif lag < 0
            Xi(1:end+lag,l) = xi(1-lag:end);
        else
            Xi(:,l) = xi;
        end
    end

    X = [X Xi];   % concatenate
    col_tracker = [col_tracker; repmat(i,nL_i,1)];
end

%% ---------------- VALID INDICES ----------------
valid = sum(X~=0,2)>0;
X = X(valid,:);
y = y(valid);
Z = Z(valid,:);

N = length(y);

%% ---------------- CV SETUP ----------------
cv = cvpartition(N,'KFold',n_folds);

% storage
beta_folds = zeros(size(X,2), n_folds,'single');
R2_folds = zeros(n_folds,1);
R2_reduced = zeros(p,n_folds);

%% ---------------- CV LOOP ----------------
for f = 1:n_folds
    fprintf('Fold %d/%d\n',f,n_folds)

    tr = training(cv,f);
    te = test(cv,f);

    Xt = X(tr,:);
    Xte = X(te,:);
    yt = y(tr);
    yte = y(te);

    Zt = Z(tr,:);
    Zte = Z(te,:);

    %% ---- random effect residualization (memory-safe)
    Zt_d  = double(Zt);
    Zte_d = double(Zte);
    yt_d  = double(yt);
    yte_d = double(yte);
    
    beta_re = (Zt_d' * Zt_d) \ (Zt_d' * yt_d);
    
    yt_res  = single( yt_d  - Zt_d  * beta_re );
    yte_res = single( yte_d - Zte_d * beta_re );

    %% ---- elastic net
    Xt = single(full(Xt));
    Xte = single(full(Xte));

    [B,Fit] = lasso(Xt, yt_res, ...
    'Alpha', alpha, ...
    'Lambda', lambda, ...
    'Standardize', true, ...
    'CV', 5);   % nested CV inside training fold

    idx = Fit.IndexMinMSE;   % best lambda
    beta = B(:,idx);
    b0   = Fit.Intercept(idx);

    beta_folds(:,f) = beta;

    yhat = Xte*beta + b0;
    SSres = sum((yte_res - yhat).^2);
    SStot = sum((yte_res - mean(yt_res)).^2);
    R2_folds(f) = 1 - SSres/SStot;

    %% ---- leave-one-out contribution
    for pi = 1:p
        cols = col_tracker ~= pi;

        Xtr_red = Xt(:,cols);
        Xte_red = Xte(:,cols);

        [B2,F2] = lasso(Xtr_red, yt_res, ...
            'Alpha', alpha, ...
            'Lambda', lambda, ...
            'Standardize', true, ...
            'CV', 5);
        
        idx2 = F2.IndexMinMSE;
        beta2 = B2(:,idx2);
        b02   = F2.Intercept(idx2);

        yhat2 = Xte_red*beta2 + b02;

        SSres2 = sum((yte_res - yhat2).^2);
        R2_red = 1 - SSres2/SStot;

        R2_reduced(pi,f) = R2_red;
    end
end

%% ---------------- KERNEL EXTRACTION ----------------
str = 1;
fin = length(keep_lags{1});

for i = 1:p
    which_pred(str:fin) = i;

    if i < p
        str = fin + 1;
        fin = fin + length(keep_lags{i+1});
    end
end

%% ---------------- CONTRIBUTIONS ----------------
R2_full = mean(R2_folds);
contrib = zeros(p,n_folds);

for f = 1:n_folds
    for i = 1:p
        contrib(i,f) = (R2_folds(f) - R2_reduced(i,f)) / R2_folds(f);
    end
end

contrib_mean = mean(contrib,2);

%% ---------------- PLOTTING ----------------

% kernels
lims = [[-1 4];
        [-5 50];
        [-5 10];
        [-5 40]];

figure;
set(gcf, 'Units', 'normalized', 'OuterPosition', [0 0 .2 .7])
for i = 1:p
    subplot(p,1,i)
    plot(keep_lags{i}/d_fs, mean(beta_folds(which_pred==i,:),2),'LineWidth',2)
    ylabel(predictor_names{i})
    xlim([keep_lags{i}(1)/d_fs keep_lags{i}(end)/d_fs])
    ylim(lims(i,:))
    pbaspect([1 1 1])
    box off
end
xlabel('Lag (s)')
sgtitle({'Response kernels'; ...
    '(mean across CV folds)'})
set(gcf, 'renderer', 'painters')
print('model2 kernels', '-dpdf')

% contribution bars per fold
figure;
bar(contrib')
legend(predictor_names,'Location','bestoutside')
xlabel('CV fold')
ylabel('Relative contribution')
title('Predictor contributions per CV fold')

% mean contribution
figure;
bar(contrib_mean)
set(gca,'XTickLabel',predictor_names)
ylabel('Mean relative contribution')
title('Mean predictor contribution')

% model performance
figure;
bar(R2_folds)
ylabel('R^2 per fold')
xlabel('CV fold')
title(sprintf('Model performance (mean R^2 = %.3f)',mean(R2_folds)))

save('model2', 'contrib', 'R2_folds', 'beta_folds', 'keep_lags')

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