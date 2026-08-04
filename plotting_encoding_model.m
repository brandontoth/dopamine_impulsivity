%% Group kernels
d_fs = 50;
beta_early = cat(2,early.beta);
beta_late  = cat(2,late.beta);

% ---------------- KERNEL EXTRACTION ----------------
p = 4;
predictor_names = results(1).predictor_names;
col_tracker = results(1).col_tracker;
keep_lags   = results(1).keep_lags;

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

    beta_e = beta_early(idx,:);

    hold on

    sem = std(beta_e,0,2)/sqrt(size(beta_e,2));

    x = keep_lags{i}/d_fs;

    fill([x fliplr(x)],...
        [mean(beta_e,2)'+sem' ...
        fliplr(mean(beta_e,2)'-sem')],...
        'k',...
        'FaceAlpha',0.2,...
        'EdgeColor','none')

    plot(keep_lags{i}/d_fs,...
        mean(beta_e,2),...
        'LineWidth',2)

    ylabel(predictor_names{i})

    beta_l = beta_late(idx,:);

    sem = std(beta_l,0,2)/sqrt(size(beta_l,2));

    x = keep_lags{i}/d_fs;

    fill([x fliplr(x)],...
        [mean(beta_l,2)'+sem' ...
        fliplr(mean(beta_l,2)'-sem')],...
        'k',...
        'FaceAlpha',0.2,...
        'EdgeColor','none')

    plot(keep_lags{i}/d_fs,...
        mean(beta_l,2),...
        'LineWidth',2)

    box off
    ylim([-1 3])
    xlim([min(x) max(x)])
    pbaspect([1 1 1])
end

xlabel('Lag (s)')
sgtitle('Population response kernels')
set(gcf,'renderer','painters')

%%
r2_early = cat(2,early.R2);
r2_late  = cat(2,late.R2);

figure

bar([mean(r2_early) mean(r2_late)])
hold on

scatter(1, r2_early, 'k'); scatter(2, r2_late,'k', 'filled')
errorbar(1,...
    mean(r2_early),...
    std(r2_early)/sqrt(length(r2_early)),...
    'k',...
    'LineWidth',2)
errorbar(2,...
    mean(r2_late),...
    std(r2_late)/sqrt(length(r2_late)),...
    'k',...
    'LineWidth',2)

ylabel('Cross-validated R^2')
title('Model performance across mice')

plot([r2_early; r2_late], 'k')

box off
set(gcf, 'renderer', 'painters')