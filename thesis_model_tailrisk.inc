% FILE IV - thesis_model_tailrisk.inc
% Part IA: baseline long simulation -- moments, skewness/kurtosis,
%         Output-/Spread-at-Risk (5.3.1/5.3.2) with T=20000, seed=42
% Part 1B: Monte Carlo replication
% Part II: tail risk vs phi -- does home bias amplify the SHAPE of the
%         ergodic distribution, not just the point response to a shock?
%         (New relative to the original pipeline; verified 2026-08-20 to
%         produce a genuine, non-monotonic finding -- see
%         chart_pack_explained.md for the economic reading.) Includes a
%         second-seed (tailSeed2=777) robustness check on the Output-at-
%         Risk-vs-phi U-shape, added 2026-08-25 -- see
%         chart_pack_explained.md Limitations §L2.
% Part III: ergodic joint distribution of (spread, leverage) -- the
%         sovereign-bank loop directly, not through an IRF.

%==========================================================================
%  PART I -- baseline tail risk (T=20000)
%==========================================================================
tailT      = 20000;
tailBurnin = 2000;
tailSeed   = 42;

rng(tailSeed);
nshk_t = M_.exo_nbr;
jtheta_t = strcmp(M_.exo_names,'etheta');
ex_t = zeros(tailBurnin+tailT, nshk_t);
ex_t(:,jtheta_t) = sqrt(M_.Sigma_e(jtheta_t,jtheta_t)) * randn(tailBurnin+tailT,1);
path_t = simult_(M_, options_, oo_.dr.ys, oo_.dr, ex_t, korder);
path_t = path_t(:, M_.maximum_lag+tailBurnin+1:end);

varList_t = {'y','c','spread','Nb','lev'};
labels_t  = {'Output','Consumption','Sovereign spread','Bank net worth','Bank leverage'};

fprintf('\n=========== TAIL-RISK MOMENTS (T=%d, seed=%d) ===========\n', tailT, tailSeed);
fprintf('%-20s %10s %10s %10s %10s\n','Variable','Mean','Std','Skew','Kurt');
rowsOut_t = cell(numel(varList_t),5);
for v = 1:numel(varList_t)
    jv = strcmp(M_.endo_names, varList_t{v});
    x  = path_t(jv,:);
    m  = mean(x); sd = std(x); sk = skewness(x); ku = kurtosis(x);
    fprintf('%-20s %10.4f %10.4f %10.4f %10.4f\n', labels_t{v}, m, sd, sk, ku);
    rowsOut_t(v,:) = {labels_t{v}, m, sd, sk, ku};
end

jy_t = strcmp(M_.endo_names,'y'); jspread_t = strcmp(M_.endo_names,'spread');
oar = prctile(path_t(jy_t,:),5);
sar = prctile(path_t(jspread_t,:),95);
fprintf('\n---- Output-at-Risk / Spread-at-Risk (5th/95th percentiles, levels) ----\n');
fprintf('  Output-at-Risk (5th pct level):   %.6f  (steady state %.6f)\n', oar, oo_.dr.ys(jy_t));
fprintf('  Spread-at-Risk (95th pct level):  %.6f  (steady state %.6f)\n', sar, oo_.dr.ys(jspread_t));

Tout_t = cell2table(rowsOut_t, 'VariableNames', {'Variable','Mean','Std','Skewness','Kurtosis'});
writetable(Tout_t, 'tables/table_tail_risk_moments.csv');

% Contemporaneous correlation matrix, baseline (phi=0.03), same
% varList_t/labels_t and the SAME simulated path_t as the moments above --
% reusing it rather than resimulating keeps the two tables from ever
% drifting out of sync with each other.
Xcorr_t = zeros(numel(varList_t), size(path_t,2));
for v = 1:numel(varList_t)
    jv = strcmp(M_.endo_names, varList_t{v});
    Xcorr_t(v,:) = path_t(jv,:);
end
Ccorr_t = corrcoef(Xcorr_t');
fprintf('\n=========== BASELINE ERGODIC CORRELATION MATRIX (T=%d, seed=%d) ===========\n', tailT, tailSeed);
fprintf('%-20s', ''); for v=1:numel(labels_t), fprintf('%16s', labels_t{v}); end; fprintf('\n');
for r1 = 1:numel(labels_t)
    fprintf('%-20s', labels_t{r1});
    for c1 = 1:numel(labels_t), fprintf('%16.4f', Ccorr_t(r1,c1)); end
    fprintf('\n');
end
Tcorr_t = array2table(Ccorr_t, 'VariableNames', matlab.lang.makeValidName(labels_t), 'RowNames', labels_t);
writetable(Tcorr_t, 'tables/table_correlation_baseline.csv', 'WriteRowNames', true);


tailXLim = cell(1, numel(varList_t));
tailYLim = cell(1, numel(varList_t));

fh_tail = figure('Name','Fig_TailRisk_Distributions','Position',[60 60 1200 750]);
set(fh_tail, 'Renderer', 'painters');
for v = 1:numel(varList_t)
    jv = strcmp(M_.endo_names, varList_t{v});
    x  = path_t(jv,:);
    subplot(2,3,v); hold on;
    histogram(x, 60, 'Normalization','pdf', 'FaceColor',[0.30 0.55 0.75], 'EdgeColor','none');
    xline(oo_.dr.ys(jv), '-', 'Color',[0.2 0.2 0.2], 'LineWidth',1.4);
    if strcmp(varList_t{v},'y')
        xline(oar, '--', 'Color',[0.75 0.2 0.2], 'LineWidth',1.6);
    elseif strcmp(varList_t{v},'spread')
        xline(sar, '--', 'Color',[0.75 0.2 0.2], 'LineWidth',1.6);
    end
    title(labels_t{v}, 'Interpreter','tex', 'FontSize',12, 'FontWeight','bold');
    xlabel('level', 'FontSize',10); ylabel('density', 'FontSize',10);
    set(gca,'FontSize',9);
    tailXLim{v} = xlim(gca);
    tailYLim{v} = ylim(gca);
end

ax6 = subplot(2,3,6); axis(ax6,'off'); hold(ax6,'on');
hDummy1 = plot(ax6, nan, nan, '-',  'Color',[0.2 0.2 0.2],  'LineWidth',1.4);
hDummy2 = plot(ax6, nan, nan, '--', 'Color',[0.75 0.2 0.2], 'LineWidth',1.6);
legend(ax6, [hDummy1 hDummy2], ...
    {'steady state','Output-at-Risk (p5) / Spread-at-Risk (p95)'}, ...
    'Location','north', 'FontSize',10, 'Box','off');

drawnow;
try
    savefig(fh_tail, 'graphics/Fig_TailRisk_Distributions.fig');
    exportgraphics(fh_tail, 'graphics/Fig_TailRisk_Distributions.png', 'Resolution', 150);
catch ME
    fprintf(2, '  [WARNING] Fig_TailRisk_Distributions: figure export failed (%s) -- numeric results are unaffected, only this PNG/.fig is missing.\n', ME.message);
end
if isvalid(fh_tail), close(fh_tail); end

fprintf('\n[tailrisk.inc] Part A done: Fig_TailRisk_Distributions, tables/table_tail_risk_moments.csv\n');

%==========================================================================
%  PART 1B -- Monte Carlo replication
%==========================================================================
mcN               = 1000;  
mcSeedBase        = 1000; 
mcCheckpointEvery = 20;

mcVars   = varList_t;
mcLabels = labels_t;
nMcVar   = numel(mcVars);

mcMean = zeros(mcN, nMcVar); mcStd = zeros(mcN, nMcVar);
mcSkew = zeros(mcN, nMcVar); mcKurt = zeros(mcN, nMcVar);
mcCorr = zeros(mcN, nMcVar, nMcVar);

% Pooled sample across all replications (mcN*tailT quarters total) this
% is what makes the result robust than any single draw. More simulated data means
% lower sampling error on the moments themselves, the same logic as one
% much longer simulation, just assembled from independent replications.
poolData = zeros(nMcVar, mcN*tailT);

fprintf('\n[tailrisk.inc] Starting Monte Carlo replication check: %d reps of T=%d (baseline phi=0.03)\n', mcN, tailT);
ticMC = tic;
for r = 1:mcN
    rng(mcSeedBase + r);
    ex_mc = zeros(tailBurnin+tailT, nshk_t);
    ex_mc(:,jtheta_t) = sqrt(M_.Sigma_e(jtheta_t,jtheta_t)) * randn(tailBurnin+tailT,1);
    path_mc = simult_(M_, options_, oo_.dr.ys, oo_.dr, ex_mc, korder);
    path_mc = path_mc(:, M_.maximum_lag+tailBurnin+1:end);

    Xmc = zeros(nMcVar, size(path_mc,2));
    for v = 1:nMcVar
        jv = strcmp(M_.endo_names, mcVars{v});
        x  = path_mc(jv,:);
        Xmc(v,:)    = x;
        mcMean(r,v) = mean(x);
        mcStd(r,v)  = std(x);
        mcSkew(r,v) = skewness(x);
        mcKurt(r,v) = kurtosis(x);
    end
    mcCorr(r,:,:) = corrcoef(Xmc');
    poolData(:, (r-1)*tailT + (1:tailT)) = Xmc;

    if r==1 || mod(r,10)==0
        elapsed = toc(ticMC);
        fprintf('  rep %d/%d done, %.1fs elapsed, ~%.2fs/rep, est. total %.1f min\n', ...
            r, mcN, elapsed, elapsed/r, (elapsed/r)*mcN/60);
    end
    if mod(r, mcCheckpointEvery)==0 || r==mcN
        save('tables/tailrisk_mc_checkpoint.mat', 'mcMean','mcStd','mcSkew','mcKurt','mcCorr', ...
             'mcVars','mcLabels','r','mcN','tailT','tailBurnin','mcSeedBase');
    end
end
fprintf('[tailrisk.inc] Monte Carlo replication check done: %d reps, %.1f min total.\n', mcN, toc(ticMC)/60);

rowsMC = cell(nMcVar, 9);
fprintf('\n=========== MONTE CARLO MOMENT STABILITY (%d reps, T=%d each) ===========\n', mcN, tailT);
fprintf('%-20s %10s %10s %10s %10s %10s %10s %10s %10s\n', 'Variable', ...
    'Mean(mean)','SE(mean)','Mean(std)','SE(std)','Mean(skew)','SE(skew)','Mean(kurt)','SE(kurt)');
for v = 1:nMcVar
    row = {mcLabels{v}, mean(mcMean(:,v)), std(mcMean(:,v)), mean(mcStd(:,v)), std(mcStd(:,v)), ...
           mean(mcSkew(:,v)), std(mcSkew(:,v)), mean(mcKurt(:,v)), std(mcKurt(:,v))};
    rowsMC(v,:) = row;
    fprintf('%-20s %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f %10.4f\n', row{:});
end
TmomMC = cell2table(rowsMC, 'VariableNames', ...
    {'Variable','MeanOfMean','SEOfMean','MeanOfStd','SEOfStd','MeanOfSkew','SEOfSkew','MeanOfKurt','SEOfKurt'});
writetable(TmomMC, 'tables/table_tail_risk_moments_mc.csv');

corrMeanMC  = squeeze(mean(mcCorr,1));
corrStdMC   = squeeze(std(mcCorr,0,1));
TcorrMeanMC = array2table(corrMeanMC, 'VariableNames', matlab.lang.makeValidName(mcLabels), 'RowNames', mcLabels);
TcorrStdMC  = array2table(corrStdMC,  'VariableNames', matlab.lang.makeValidName(mcLabels), 'RowNames', mcLabels);
writetable(TcorrMeanMC, 'tables/table_correlation_baseline_mc_mean.csv', 'WriteRowNames', true);
writetable(TcorrStdMC,  'tables/table_correlation_baseline_mc_se.csv',  'WriteRowNames', true);

save('tables/tailrisk_mc.mat', 'mcMean','mcStd','mcSkew','mcKurt','mcCorr','mcVars','mcLabels','mcN','tailT','tailBurnin','mcSeedBase');
fprintf('[tailrisk.inc] Monte Carlo results saved: tables/table_tail_risk_moments_mc.csv, tables/table_correlation_baseline_mc_mean.csv, tables/table_correlation_baseline_mc_se.csv, tables/tailrisk_mc.mat\n');


rowsPool = cell(nMcVar, 5);
fprintf('\n=========== POOLED MOMENTS (N=%d, %d reps of T=%d) ===========\n', mcN*tailT, mcN, tailT);
fprintf('%-20s %10s %10s %10s %10s\n','Variable','Mean','Std','Skew','Kurt');
for v = 1:nMcVar
    x  = poolData(v,:);
    m  = mean(x); sd = std(x); sk = skewness(x); ku = kurtosis(x);
    fprintf('%-20s %10.4f %10.4f %10.4f %10.4f\n', mcLabels{v}, m, sd, sk, ku);
    rowsPool(v,:) = {mcLabels{v}, m, sd, sk, ku};
end
TpoolMom = cell2table(rowsPool, 'VariableNames', {'Variable','Mean','Std','Skewness','Kurtosis'});
writetable(TpoolMom, 'tables/table_tail_risk_moments_pooled.csv');

CcorrPool = corrcoef(poolData');
TcorrPool = array2table(CcorrPool, 'VariableNames', matlab.lang.makeValidName(mcLabels), 'RowNames', mcLabels);
writetable(TcorrPool, 'tables/table_correlation_baseline_pooled.csv', 'WriteRowNames', true);

jy_pool = strcmp(mcVars,'y'); jspread_pool = strcmp(mcVars,'spread');
oar_pool = prctile(poolData(jy_pool,:), 5);
sar_pool = prctile(poolData(jspread_pool,:), 95);

fh_pooled = figure('Name','Fig_TailRisk_Distributions_Pooled','Position',[60 60 1200 750]);
set(fh_pooled, 'Renderer', 'painters');
for v = 1:nMcVar
    x  = poolData(v,:);
    jv = strcmp(M_.endo_names, mcVars{v});
    subplot(2,3,v); hold on;
    % BinLimits pinned to the seed=42 figure's own range (tailXLim{v}), not
    % [min(x) max(x)] of the pooled sample -- otherwise most of the 100
    % bins would fall on the negligible-probability tail draws that only
    % show up because N is 1000x larger here, leaving few bins inside the
    % actually-comparable window and defeating the point of pooling.
    histogram(x, 100, 'Normalization','pdf', 'BinLimits', tailXLim{v}, 'FaceColor',[0.30 0.55 0.75], 'EdgeColor','none');
    xg = linspace(tailXLim{v}(1), tailXLim{v}(2), 200);
    plot(xg, normpdf(xg, mean(x), std(x)), ':', 'Color',[0.35 0.35 0.35], 'LineWidth',1.6);
    xline(oo_.dr.ys(jv), '-', 'Color',[0.2 0.2 0.2], 'LineWidth',1.4);
    if strcmp(mcVars{v},'y')
        xline(oar_pool, '--', 'Color',[0.75 0.2 0.2], 'LineWidth',1.6);
    elseif strcmp(mcVars{v},'spread')
        xline(sar_pool, '--', 'Color',[0.75 0.2 0.2], 'LineWidth',1.6);
    end
    title(mcLabels{v}, 'Interpreter','tex', 'FontSize',12, 'FontWeight','bold');
    xlabel('level', 'FontSize',10); ylabel('density', 'FontSize',10);
    set(gca,'FontSize',9);
    xlim(tailXLim{v});
    ylim(tailYLim{v});
end

ax6 = subplot(2,3,6); axis(ax6,'off'); hold(ax6,'on');
hDummy1 = plot(ax6, nan, nan, '-',  'Color',[0.2 0.2 0.2],  'LineWidth',1.4);
hDummy2 = plot(ax6, nan, nan, '--', 'Color',[0.75 0.2 0.2], 'LineWidth',1.6);
hDummy3 = plot(ax6, nan, nan, ':',  'Color',[0.35 0.35 0.35], 'LineWidth',1.6);
legend(ax6, [hDummy1 hDummy2 hDummy3], ...
    {'steady state','Output-at-Risk (p5) / Spread-at-Risk (p95)','Normal(mean,std) reference'}, ...
    'Location','north', 'FontSize',10, 'Box','off');

drawnow;
try
    savefig(fh_pooled, 'graphics/Fig_TailRisk_Distributions_Pooled.fig');
    exportgraphics(fh_pooled, 'graphics/Fig_TailRisk_Distributions_Pooled.png', 'Resolution', 150);
catch ME
    fprintf(2, '  [WARNING] Fig_TailRisk_Distributions_Pooled: figure export failed (%s) -- numeric results are unaffected, only this PNG/.fig is missing.\n', ME.message);
end
if isvalid(fh_pooled), close(fh_pooled); end

fprintf('[tailrisk.inc] Pooled results saved: tables/table_tail_risk_moments_pooled.csv, tables/table_correlation_baseline_pooled.csv, graphics/Fig_TailRisk_Distributions_Pooled.png\n');

%==========================================================================
%  PART II -- tail risk vs phi (new)
%==========================================================================
phiGrid_tr = unique([0, 0.01:0.02:0.49, 0.50]);
tailT_sw     = 10000;    % shorter than Part A -- time budget for 7 re-solves
tailBurnin_sw = 2000;
varList_sw   = {'y','c','spread','Nb','lev','Ne','i'};

TR = struct();
TR2 = struct();
tailSeed2 = 777;   % second independent seed -- robustness check for the Output-at-Risk-vs-phi U-shape (added 2026-08-25)
ticPartII = tic;
for p = 1:numel(phiGrid_tr)
    phiVal = phiGrid_tr(p);
    tPoint = tic;
    fprintf('\n[tailrisk.inc] phi-sweep point %d/%d: phi=%.4g\n', p, numel(phiGrid_tr), phiVal);
    try
        set_param_value('phi', phiVal);
        steady;
        stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);

        rng(tailSeed);   % SAME seed at every phi -- isolates the phi effect from shock-draw luck
        nshk_sw = M_.exo_nbr;
        jtheta_sw = strcmp(M_.exo_names,'etheta');
        ex_sw = zeros(tailBurnin_sw+tailT_sw, nshk_sw);
        ex_sw(:,jtheta_sw) = sqrt(M_.Sigma_e(jtheta_sw,jtheta_sw)) * randn(tailBurnin_sw+tailT_sw,1);
        path_sw = simult_(M_, options_, oo_.dr.ys, oo_.dr, ex_sw, korder);
        path_sw = path_sw(:, M_.maximum_lag+tailBurnin_sw+1:end);

        TR(p).ok  = true;
        TR(p).phi = phiVal;
        TR(p).names = M_.endo_names;
        TR(p).ss  = oo_.dr.ys;
        for v = 1:numel(varList_sw)
            jv = strcmp(M_.endo_names, varList_sw{v});
            x  = path_sw(jv,:);
            TR(p).(['m_'  varList_sw{v}]) = mean(x);
            TR(p).(['sk_' varList_sw{v}]) = skewness(x);
            TR(p).(['ku_' varList_sw{v}]) = kurtosis(x);
            TR(p).(['pctl_' varList_sw{v}]) = prctile(x,[1 5 10 25 50 75 90 95 99]);
        end
        if ismember(phiVal, [0.03, 0.25, 0.50])
            TR(p).raw_lev    = path_sw(strcmp(M_.endo_names,'lev'),:);
            TR(p).raw_spread = path_sw(strcmp(M_.endo_names,'spread'),:);
            TR(p).raw_y      = path_sw(strcmp(M_.endo_names,'y'),:);
        end

        % ---- second, independent shared draw at the SAME solved decision
        % rule -- seed-robustness check for the Output-at-Risk-vs-phi shape.
        % No re-solve needed (steady/stoch_simul already done above for this
        % phi), so this is nearly free relative to the rest of the loop.
        rng(tailSeed2);
        ex_sw2 = zeros(tailBurnin_sw+tailT_sw, nshk_sw);
        ex_sw2(:,jtheta_sw) = sqrt(M_.Sigma_e(jtheta_sw,jtheta_sw)) * randn(tailBurnin_sw+tailT_sw,1);
        path_sw2 = simult_(M_, options_, oo_.dr.ys, oo_.dr, ex_sw2, korder);
        path_sw2 = path_sw2(:, M_.maximum_lag+tailBurnin_sw+1:end);

        y_sw2 = path_sw2(strcmp(M_.endo_names,'y'),:);
        TR2(p).ok   = true;
        TR2(p).phi  = phiVal;
        TR2(p).m_y  = mean(y_sw2);
        TR2(p).p5_y = prctile(y_sw2, 5);
        TR2(p).OaR  = 100*(TR2(p).m_y - TR2(p).p5_y)/TR2(p).m_y;
    catch ME
        fprintf(2, '  phi=%.4g FAILED: %s\n', phiVal, ME.message);
        TR(p).ok = false; TR(p).phi = phiVal;
        TR2(p).ok = false; TR2(p).phi = phiVal;
    end
    fprintf('  [tailrisk.inc] point %d/%d (phi=%.4g) took %.1fs\n', p, numel(phiGrid_tr), phiVal, toc(tPoint));
end
fprintf('[tailrisk.inc] Part II (phi-sweep, %d points): %.1f min total, %.1fs/point average.\n', ...
    numel(phiGrid_tr), toc(ticPartII)/60, toc(ticPartII)/numel(phiGrid_tr));
save('tables/tailrisk_vs_phi.mat', 'TR', 'phiGrid_tr', 'tailT_sw', 'tailBurnin_sw', 'tailSeed', 'varList_sw');

local_plot_tailrisk_vs_phi(TR, 'graphics');


fprintf('\n=========== OUTPUT-AT-RISK vs PHI: SEED-ROBUSTNESS CHECK ===========\n');
fprintf('%-8s %14s %14s %10s\n', 'phi', 'OaR seed=42', 'OaR seed=777', 'diff(pp)');
rowsRobust = cell(numel(phiGrid_tr), 4);
OaR1_all = nan(numel(phiGrid_tr),1);
OaR2_all = nan(numel(phiGrid_tr),1);
for p = 1:numel(phiGrid_tr)
    if TR(p).ok
        OaR1_all(p) = 100*(TR(p).m_y - TR(p).pctl_y(2))/TR(p).m_y;  % pctl_y(2) = 5th pctile ([1 5 10 25 50 75 90 95 99])
    end
    if TR2(p).ok
        OaR2_all(p) = TR2(p).OaR;
    end
    fprintf('%-8.4g %14.4f %14.4f %10.4f\n', phiGrid_tr(p), OaR1_all(p), OaR2_all(p), OaR2_all(p)-OaR1_all(p));
    rowsRobust(p,:) = {phiGrid_tr(p), OaR1_all(p), OaR2_all(p), OaR2_all(p)-OaR1_all(p)};
end
TRobust = cell2table(rowsRobust, 'VariableNames', {'phi','OaR_seed42','OaR_seed777','Diff_pp'});
writetable(TRobust, 'tables/table_oar_phi_seed_robustness.csv');

[minVal1, minIdx1] = min(OaR1_all);
[minVal2, minIdx2] = min(OaR2_all);
isUshape1 = OaR1_all(1) > minVal1 && OaR1_all(end) > minVal1;
isUshape2 = OaR2_all(1) > minVal2 && OaR2_all(end) > minVal2;
fprintf('\n  Seed 42  minimum OaR = %.4f at phi=%.4g\n', minVal1, phiGrid_tr(minIdx1));
fprintf('  Seed 777 minimum OaR = %.4f at phi=%.4g\n', minVal2, phiGrid_tr(minIdx2));
fprintf('  U-shape present (both endpoints above interior minimum)?  seed=42: %d   seed=777: %d\n', isUshape1, isUshape2);

save('tables/tailrisk_vs_phi_seed_robustness.mat', 'TR2', 'tailSeed2', 'OaR1_all', 'OaR2_all', 'phiGrid_tr');
fprintf('[tailrisk.inc] Part II robustness check done: tables/table_oar_phi_seed_robustness.csv, tables/tailrisk_vs_phi_seed_robustness.mat\n');

% ---- restore baseline before Part C / before sensitivity.inc runs -------
M_.params = baseline_params;
steady;
stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);

fprintf('[tailrisk.inc] Part B done: Fig_TailRisk_vs_Phi, tables/tailrisk_vs_phi.mat\n');

%==========================================================================
%  PART III -- ergodic joint distribution of (spread, leverage)
%==========================================================================
local_plot_leverage_spread_joint(TR, 'graphics');
fprintf('[tailrisk.inc] Part C done: Fig_Leverage_Spread_Ergodic\n');
