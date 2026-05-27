expr = '(?<=BT)(\d+)(?=)';
files = dir('*.mat');
list = [];

for idx = 1:length(files)
    tokens = regexp(files(idx).name, expr, 'tokens');
    id     = str2double(tokens{1}{1}); 

    rep_id = repelem(id, 5);
    rep_id = rep_id(:);

    list = [list; rep_id];
end

%% data
resp_3s_late = [];
resp_1p5s_early = [];

mouse_ids_3s = [];
mouse_ids_1p5s = [];

%% ===== EXAMPLE FOR 3s_late =====
% resp_3s_late = 10x50 double
[n_windows, n_mice] = size(resp_3s_late);

response = resp_3s_late(:);  % flatten column-wise

animal_id = repmat(mouse_ids_3s, n_windows, 1);
animal_id = animal_id(:);  % flatten to match response

% sliding window number (1-10)
window_num = repmat((1:n_windows)', n_mice, 1);

% task label
task = repmat({'3s_late'}, n_windows*n_mice, 1);

%% ===== SAME FOR 1.5s early =====
[n_windows, n_mice] = size(resp_1p5s_early);
response2 = resp_1p5s_early(:);

animal_id2 = repmat(mouse_ids_1p5s, n_windows, 1);
animal_id2 = animal_id2(:);
window_num2 = repmat((1:n_windows)', n_mice, 1);
task2 = repmat({'1.5s_early'}, n_windows*n_mice, 1);

%% ===== CONCATENATE ALL TASKS =====
response_all = [response; response2];
animal_id_all = [animal_id; animal_id2];
window_all = [window_num; window_num2];
task_all = [task; task2]; 

%% ===== CREATE TABLE =====
tbl = table(response_all, task_all, animal_id_all, window_all, ...
    'VariableNames', {'Value','Task','ID','Window'});

% categorical variables
tbl.Task = categorical(tbl.Task);
tbl.ID   = categorical(tbl.ID);
tbl.Window = categorical(tbl.Window);  % optional

%% ===== FIT LME =====
lme = fitlme(tbl, 'Value ~ Task*Window + (1|ID)');

FE = fixedEffects(lme);                % coefficient estimates
SE = lme.CoefficientCovariance;        % covariance matrix
CI = coefCI(lme);                      % 95% CI
names = lme.CoefficientNames;          % names of coefficients
pvals = lme.Coefficients.pValue;       % p-values
tstats = lme.Coefficients.tStat;       % t-statistics

% Create a clean table
results = table(names', FE, tstats, pvals, CI(:,1), CI(:,2), ...
    'VariableNames', {'Coefficient','Estimate','tStat','pValue','Lower95','Upper95'});

disp(lme)

%%
coef_names = lme.CoefficientNames;

n_windows = 10;

pvals  = zeros(n_windows,1);
Fstats = zeros(n_windows,1);

for k = 1:n_windows
    
    C = zeros(1, length(coef_names));
    
    % Base task effect (Window 1)
    C(strcmp(coef_names,'Task_3s_late')) = 1;
    
    % Add interaction term if not Window 1
    if k > 1
        interaction_name = sprintf('Task_3s_late:Window_%d', k);
        C(strcmp(coef_names, interaction_name)) = 1;
    end
    
    % Run contrast
    [p,F] = coefTest(lme, C);
    
    pvals(k)  = p;
    Fstats(k) = F;
end

%% ===== Build table cleanly =====
results_table = table((1:n_windows)', pvals, Fstats, ...
    'VariableNames', {'Window','pValue','Fstat'});

%% ===== FDR correction =====
qvals = mafdr(pvals, 'BHFDR', true);
results_table.FDR_pValue = qvals;

%% ===== Significance stars =====
sig = strings(n_windows,1);
for i = 1:n_windows
    if qvals(i) < 0.0001
        sig(i) = "****";
    elseif qvals(i) < 0.001
        sig(i) = "***";
    elseif qvals(i) < 0.01
        sig(i) = "**";
    elseif qvals(i) < 0.05
        sig(i) = "*";
    else
        sig(i) = "ns";
    end
end

results_table.Significance = sig;

disp(results_table);