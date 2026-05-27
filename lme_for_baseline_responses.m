clear, clc, close all

expr = '(?<=BT)(\d+)(?=)';
files = dir('*.mat');
list = [];

for idx = 1:length(files)
    load(files(idx).name)

    tokens = regexp(files(idx).name, expr, 'tokens');
    id     = str2double(tokens{1}{1}); 

    rep_id = repelem(id, size(triggers_da.triggerOmittedLight,1));
    rep_id = rep_id(:);

    list = [list; rep_id];
end

%%
% ===== PASTE RAW DATA HERE =====
resp_10s_late   = [];
id_10s_late     = [];

resp_3s_early   = [];
id_3s_early     = [];

resp_3s_late    = [];
id_3s_late      = [];

resp_1p5s_early  = [];
id_1p5s_early    = [];

resp_1p5s_late   = [];
id_1p5s_late     = [];

%% ===== CONCATENATE =====
response = [resp_10s_late;
            resp_3s_early;
            resp_3s_late;
            resp_1p5s_early;
            resp_1p5s_late];

animal_id = [id_10s_late;
             id_3s_early;
             id_3s_late;
             id_1p5s_early;
             id_1p5s_late];

stage = [repmat({'10s_late'},   length(resp_10s_late),1);
         repmat({'3s_early'},   length(resp_3s_early),1);
         repmat({'3s_late'},    length(resp_3s_late),1);
         repmat({'1p5s_early'}, length(resp_1p5s_early),1);
         repmat({'1p5s_late'},  length(resp_1p5s_late),1)];

%% ===== TABLE =====
tbl = table(response, categorical(stage), categorical(animal_id), ...
            'VariableNames', {'Response','Stage','Mouse'});

lme = fitlme(tbl, 'Response ~ Stage + (1|Mouse)');
an = anova(lme,'DFMethod','Satterthwaite');

%%
levels = categories(tbl.Stage);
n = numel(levels);

n_comparisons = n*(n-1)/2;

results = table( ...
    strings(n_comparisons,1), ...
    strings(n_comparisons,1), ...
    zeros(n_comparisons,1), ...
    'VariableNames', {'Stage1','Stage2','p'});

row = 1;

coef  = fixedEffects(lme);
names = lme.CoefficientNames;

for i = 1:n
    for j = i+1:n
        
        C = zeros(1,length(coef));
        
        if i == 1
            idx_j = strcmp(names, ['Stage_' char(levels{j})]);
            C(idx_j) = -1;
        elseif j == 1
            idx_i = strcmp(names, ['Stage_' char(levels{i})]);
            C(idx_i) = 1;
        else
            idx_i = strcmp(names, ['Stage_' char(levels{i})]);
            idx_j = strcmp(names, ['Stage_' char(levels{j})]);
            C(idx_i) = 1;
            C(idx_j) = -1;
        end
        
        p = coefTest(lme, C);
        
        results.Stage1(row) = string(levels{i});
        results.Stage2(row) = string(levels{j});
        results.p(row)      = p;
        
        row = row + 1;
    end
end

%% ===== FDR correction =====
qvals = mafdr(table2array(results(:,"p")), 'BHFDR', true);
results.FDR_pValue = qvals;

%% ===== Significance stars =====
sig = strings(height(results),1);
for i = 1:height(results)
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

results.Significance = sig;

disp(results);