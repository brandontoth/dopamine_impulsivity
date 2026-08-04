%% 2way RM ANOVA
contrib_early = cat(2,early.delta_R2);
contrib_late  = cat(2,late. delta_R2);

Y = [contrib_early' contrib_late'];

T = array2table(Y,'VariableNames', ...
    {'V1_C1','V2_C1','V3_C1','V4_C1', ...
    'V1_C2','V2_C2','V3_C2','V4_C2'});

% assign conditions
Variable = categorical({'tone';'light';'poke';'pellet'; ...
    'tone';'light';'poke';'pellet'});
Condition = categorical({'early';'early';'early';'early'; ...
    'late';'late';'late';'late'});
Within = table(Variable,Condition);

% fit model
rm = fitrm(T,'V1_C1-V4_C2 ~ 1','WithinDesign',Within);
 
% run anova
ranovatbl = ranova(rm,'WithinModel','Variable*Condition');

% Compare variables within each condition
multcompare(rm,'Variable','By','Condition',...
    'ComparisonType','tukey')

% Compare conditions within each variable
multcompare(rm,'Condition','By','Variable',...
    'ComparisonType','tukey')

%% mixed effects
% Mouse IDs
early_mice = 1:size(contrib_early,2);

late_mice = early_mice;
% late_mice(5) = [];   % remove missing mouse


nVars = 4;

Response  = [];
Variable  = [];
Condition = [];
Mouse     = [];

% Early condition
for i = 1:length(early_mice)

    Response  = [Response; contrib_early(:,i)];
    Variable  = [Variable; categorical({'tone';'light';'poke';'pellet'})];
    Condition = [Condition; categorical(repmat({'early'},nVars,1))];
    Mouse     = [Mouse; categorical(repmat(early_mice(i),nVars,1))];

end


% Late condition
for i = 1:length(late_mice)

    Response  = [Response; contrib_late(:,i)];
    Variable  = [Variable; categorical({'tone';'light';'poke';'pellet'})];
    Condition = [Condition; categorical(repmat({'late'},nVars,1))];
    Mouse     = [Mouse; categorical(repmat(late_mice(i),nVars,1))];

end

% Table
tbl = table(Response,Variable,Condition,Mouse);

% Mixed effects model
lme = fitlme(tbl,...
    'Response ~ Variable*Condition + (Condition|Mouse)');

% Fixed effects
anova_tbl = anova(lme);

% Early vs late contrasts within each variable

variables = categories(tbl.Variable);

results = table( ...
    strings(numel(variables),1), ...
    zeros(numel(variables),1), ...
    'VariableNames',{'Variable','p'});


coef_names = lme.CoefficientNames;

for i = 1:numel(variables)

    C = zeros(1,numel(coef_names));

    % Condition_late gives the late effect for the reference variable
    if i == 1
        C(strcmp(coef_names,'Condition_late')) = 1;
    else
        % interaction term gives additional late effect for this variable
        idx = strcmp(coef_names,...
            ['Variable_' char(variables{i}) ':Condition_late']);

        C(strcmp(coef_names,'Condition_late')) = 1;
        C(idx) = 1;
    end

    results.Variable(i) = string(variables{i});
    results.p(i) = coefTest(lme,C);

end

results.FDR_pValue = mafdr(results.p,'BHFDR',true);








%% Paired bar plot: early vs late GLM contributions

predictors = {'tone','light','poke','pellet'};

% Make sure missing mice are NaN
% contrib_early and contrib_late should both be 4 x N_mice

nPred = size(contrib_early,1);
nMice = size(contrib_early,2);

figure; hold on;

x = 1:nPred;
bar_width = 0.35;

% Bar positions
x_early = x - bar_width/2;
x_late  = x + bar_width/2;

% Means
mean_early = mean(contrib_early,2,'omitnan');
mean_late  = mean(contrib_late,2,'omitnan');

% Bars
b1 = bar(x_early, mean_early, bar_width);
b2 = bar(x_late, mean_late, bar_width);

% Individual paired points
for p = 1:nPred

    for m = 1:nMice

        y1 = contrib_early(p,m);
        y2 = contrib_late(p,m);

        % skip missing data
        if isnan(y1) || isnan(y2)
            continue
        end

        % connecting line
        plot([x_early(p) x_late(p)], ...
            [y1 y2], ...
            '-', ...
            'Color',[0.6 0.6 0.6], ...
            'LineWidth',1);

        % points
        scatter(x_early(p),y1,50,...
            'filled',...
            'MarkerFaceColor',[0.2 0.4 0.8]);

        scatter(x_late(p),y2,50,...
            'filled',...
            'MarkerFaceColor',[0.8 0.3 0.3]);
    end
end

% Formatting

xticks(x)
xticklabels(predictors)

ylabel('LOO contribution (\DeltaR^2)')
legend({'Early','Late'},'Location','best')

box off
set(gca,'FontSize',12)
set(gcf,'renderer','painters')


%% for lme
early_ids = [1 2 3 4 5];     % mouse IDs present early
late_ids  = [1 2 3 4];       % mouse IDs present late (mouse 3 missing)

% Paired plot with missing mice handled

predictors = {'tone','light','poke','pellet'};

nPred = size(contrib_early,1);

figure; hold on;

x = 1:nPred;
bar_width = 0.35;

x_early = x - bar_width/2;
x_late  = x + bar_width/2;


% Means

mean_early = mean(contrib_early,2,'omitnan');
mean_late  = mean(contrib_late,2,'omitnan');


% Bars

bar(x_early, mean_early, bar_width)
bar(x_late, mean_late, bar_width)


% Plot mice

all_ids = unique([early_ids late_ids]);

for p = 1:nPred

    for m = 1:length(all_ids)

        id = all_ids(m);

        early_idx = find(early_ids == id);
        late_idx  = find(late_ids == id);

        has_early = ~isempty(early_idx);
        has_late  = ~isempty(late_idx);

        % Early point
        if has_early
            y1 = contrib_early(p,early_idx);

            scatter(x_early(p),y1,50,...
                'filled',...
                'MarkerFaceColor',[0.2 0.4 0.8]);
        end

        % Late point
        if has_late
            y2 = contrib_late(p,late_idx);

            scatter(x_late(p),y2,50,...
                'filled',...
                'MarkerFaceColor',[0.8 0.3 0.3]);
        end

        % Connecting line only if paired
        if has_early && has_late

            plot([x_early(p) x_late(p)],...
                [y1 y2],...
                '-',...
                'Color',[0.6 0.6 0.6],...
                'LineWidth',1);

        end
    end
end


% Formatting

xticks(x)
xticklabels(predictors)

ylabel('LOO contribution (\DeltaR^2)')

legend({'Early','Late'},'Location','best')

box off
set(gca,'FontSize',12)