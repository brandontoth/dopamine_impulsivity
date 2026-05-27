CueResponse = t(:,1);
PremRate = t(:,2);
Pellets = t(:,3);
Mouse = t(:,4);
Stage = t(:,5);
Task = t(:,6);
Accuracy = t(:,7);

tbl = table(CueResponse, PremRate, Pellets, Mouse, Stage, Task, Accuracy);
figure;gscatter(tbl.PremRate, tbl.CueResponse, tbl.Mouse)
ylabel('cue response')
xlabel('premature rate')
pbaspect([1 1 1]); box off
set(gcf, 'renderer', 'painters')

figure;gscatter(tbl.Pellets, tbl.CueResponse, tbl.Mouse)
ylabel('cue response')
xlabel('# of pellets')
pbaspect([1 1 1]); box off
set(gcf, 'renderer', 'painters')

figure;gscatter(tbl.Accuracy, tbl.CueResponse, tbl.Mouse)
ylabel('cue response')
xlabel('accuracy')
pbaspect([1 1 1]); box off
set(gcf, 'renderer', 'painters')

lme_full = fitlme(tbl, ...
    'CueResponse ~ PremRate*Task + Pellets*Task + Stage*Task + Accuracy*Task + (1 | Mouse)');
lme_red  = fitlme(tbl, ...
    'CueResponse ~ Pellets*Task + Stage*Task + Accuracy*Task + (1|Mouse)');
compare(lme_red, lme_full)
vif = diag(inv(corr(tbl{:,{'Accuracy','PremRate','Pellets','Stage'}})));

%% ----- Create prediction grid -----

prem_range = linspace(min(tbl.PremRate), max(tbl.PremRate), 100)';

mean_pellets = mean(tbl.Pellets);

task_levels = unique(tbl.Task);

figure; hold on;

for ti = 1:length(task_levels)

    % Build prediction table
    pred_tbl = table;
    pred_tbl.PremRate = prem_range;
    pred_tbl.Pellets = repmat(mean_pellets, size(prem_range));
    pred_tbl.Stage = repmat(tbl.Stage(1), size(prem_range));  % assumes Stage numeric or categorical
    pred_tbl.Task = repmat(task_levels(ti), size(prem_range));
    pred_tbl.Mouse = repmat(tbl.Mouse(1), size(prem_range));
    pred_tbl.Accuracy = repmat(mean(tbl.Accuracy), size(prem_range));

    % Predict WITHOUT random effects (population-level effect)
    [yhat, yCI] = predict(lme_full, pred_tbl, ...
        'Conditional', false);

    % Plot CI band
    fill([prem_range; flipud(prem_range)], ...
         [yCI(:,1); flipud(yCI(:,2))], ...
         [0.8 0.8 0.8], ...
         'EdgeColor','none', ...
         'FaceAlpha',0.3);

    % Plot fitted line
    plot(prem_range, yhat, 'LineWidth', 2);
end

% Plot raw data
for ti = 1:length(task_levels)
    
    idx = tbl.Task == task_levels(ti);
    
    scatter(tbl.PremRate(idx), ...
            tbl.CueResponse(idx), ...
            25, 'filled', ...
            'MarkerFaceAlpha', 0.4)
end


xlabel('Premature Rate');
ylabel('Cue Response');
box off;
set(gca,'FontSize',12);
pbaspect([1 1 1])

%%
coef_tbl = lme_full.Coefficients;

% Extract fixed effects only (remove intercept)
idx = ~strcmp(coef_tbl.Name,'(Intercept)');
% idx = idx(1:5);

est = coef_tbl.Estimate(idx);
ci  = coefCI(lme_full);
ci  = ci(idx,:);

names = coef_tbl.Name(idx);

figure; hold on

for i = 1:length(est)
    plot([i i], ci(i,:), 'LineWidth', 1)
end

scatter(1:length(est), est, 40, 'filled')

xlim([0 length(est)+1])
set(gca,'XTick',1:length(est),'XTickLabel',names,'XTickLabelRotation',45)

ylabel('Coefficient Estimate')
title('Fixed Effects with 95% CI')

%%
% Change across PremRate range
delta_prem = range(tbl.PremRate);
beta_prem  = lme_full.Coefficients.Estimate(strcmp(coef_tbl.Name,'PremRate'));
effect_prem = beta_prem * delta_prem;

% Change from naive to expert
beta_stage = lme_full.Coefficients.Estimate(strcmp(coef_tbl.Name,'Stage'));
effect_stage = beta_stage;

% ---- Pellets effect across observed range ----
beta_pel = lme_full.Coefficients.Estimate(strcmp(coef_tbl.Name,'Pellets'));
delta_pel = range(tbl.Pellets);
effect_pel = beta_pel * delta_pel;

% ---- Plot ----
figure
bar([effect_prem effect_pel effect_stage])
set(gca,'XTickLabel',{'PremRate','Pellets','Stage'})
ylabel('Predicted Change in CueResponse')
title('Relative Effect Magnitudes')