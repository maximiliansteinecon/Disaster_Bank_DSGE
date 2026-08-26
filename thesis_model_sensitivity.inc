s% FILE V - thesis_model_sensitivity.inc
% Sensitivity I:        phi (home bias) -- multi-scenario GIRF panels plus a
%                       continuous sweep (peak spread / impact leverage share).

% Sensitivity II.A:       price stickiness zeta.
% Sensitivity III.A:    EIS -- psitilde=2 (baseline, EIS=0.5, Isore-Szczerbowicz
%                       2017's choice) vs psitilde=0.5 (EIS=2.0, Gourio 2012's
%                       choice); psi/chi recompute automatically (see
%                       thesis_model_block.inc's note on why they live in
%                       steady_state_model, not the parameters block).
% Sensitivity IV.A:     Deltab (sovereign haircut)
% Sensitivity V.A:      gamma (risk aversion)
% Interaction VI:       Interaction Matrix between phi (home bias) x Deltab (sovereign haircut)

colorSet = {[0.85 0.33 0.10], [0.00 0.45 0.74], [0.47 0.67 0.19], [0.49 0.18 0.56], [0.30 0.30 0.30]};
styleSet = {'--','-',':','-.','--'};

%==========================================================================
%  SENSITIVITY I -- phi (home bias)
%==========================================================================
phiScen = { 1e-4, 'Counterfactual (\phi=1e-4)'; ...
            0.03, 'Baseline (\phi=0.03)'; ...
            0.20, 'Core sweep (\phi=0.20)'; ...
            0.30, 'Beyond-calibration (\phi=0.30)'; ...
            0.50, 'Beyond-calibration (\phi=0.50)'};
Rphi = struct();
for s = 1:size(phiScen,1)
    set_param_value('phi', phiScen{s,1});
    steady;
    stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
    [g,nm,ss] = local_compute_girf(M_, options_, oo_.dr, 'etheta', shockSize, nIrf, korder, burnin, bpsVars);
    Rphi(s).names = nm; Rphi(s).girf = g; Rphi(s).ss = ss; Rphi(s).label = phiScen{s,2};
end

local_plot_multi_panel({Rphi([2 1]).label}, {Rphi(2),Rphi(1)}, bpsVars, nIrf, plotVars_baseline_A, ...
    'Fig_Sens_Phi_Headline', 'PHI SENSITIVITY -- headline: baseline vs counterfactual', ...
    shockSize, korder, 'graphics', colorSet([2 1]), styleSet([2 1]));
local_plot_multi_panel({Rphi([1 2 3]).label}, {Rphi(1),Rphi(2),Rphi(3)}, bpsVars, nIrf, plotVars_baseline_A, ...
    'Fig_Sens_Phi_CoreSweep', 'PHI SENSITIVITY -- empirically plausible range', ...
    shockSize, korder, 'graphics', colorSet([1 2 3]), styleSet([1 2 3]));
local_plot_multi_panel({Rphi([2 4 5]).label}, {Rphi(2),Rphi(4),Rphi(5)}, bpsVars, nIrf, plotVars_baseline_A, ...
    'Fig_Sens_Phi_BeyondCalibration', 'PHI SENSITIVITY -- beyond-calibration illustration (NOT empirically documented)', ...
    shockSize, korder, 'graphics', colorSet([2 4 5]), styleSet([2 4 5]));

% steady-state comparison table (5.2.1), across the same 3 phi points as
% the core sweep figure (counterfactual / baseline / core-sweep)
thetass_val = M_.params(strcmp(M_.param_names,'thetass'));
Deltak_val  = M_.params(strcmp(M_.param_names,'Deltak'));
local_steady_state_table({Rphi(1),Rphi(2),Rphi(3)}, thetass_val, Deltak_val);

% continuous sweep -- peak spread & impact leverage share vs phi
% Every-second-point compromise (step 0.02, not 0.01): halves the cost of
% full 0.01-step resolution, no extra points needed here since this grid
% isn't feeding any other figure's raw-series requirement.
phiGrid_s = [0, 0.01:0.02:0.49, 0.50];
Rsweep = struct();
ticPhiSweep = tic;
for k = 1:numel(phiGrid_s)
    Rsweep(k).phi = phiGrid_s(k);
    tPoint = tic;
    try
        set_param_value('phi', phiGrid_s(k));
        steady;
        stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
        n_inf = 0;
        if isfield(oo_.dr,'eigval'), n_inf = sum(isinf(oo_.dr.eigval)); end
        [g,nm] = local_compute_girf(M_, options_, oo_.dr, 'etheta', shockSize, nIrf, korder, burnin, bpsVars);
        jLev = strcmp(nm,'lev'); jSpread = strcmp(nm,'spread');
        lev_path = g(jLev,:);
        [~, peakIdx] = max(abs(lev_path));
        Rsweep(k).ok = true; Rsweep(k).n_inf = n_inf;
        Rsweep(k).peak_spread_bps = max(abs(g(jSpread,:)));
        Rsweep(k).impact_lev = lev_path(1);
        Rsweep(k).peak_lev   = lev_path(peakIdx);
        Rsweep(k).impact_share_pct = 100*abs(Rsweep(k).impact_lev)/abs(Rsweep(k).peak_lev);
    catch ME
        fprintf(2, '  phi-sweep FAILED at phi=%.6g: %s\n', phiGrid_s(k), ME.message);
        Rsweep(k).ok = false; Rsweep(k).n_inf = NaN; Rsweep(k).peak_spread_bps = NaN;
        Rsweep(k).impact_lev = NaN; Rsweep(k).peak_lev = NaN; Rsweep(k).impact_share_pct = NaN;
    end
    fprintf('  [sensitivity.inc] phi-sweep point %d/%d (phi=%.4g) took %.1fs\n', k, numel(phiGrid_s), phiGrid_s(k), toc(tPoint));
end
fprintf('[sensitivity.inc] Continuous phi-sweep (%d points): %.1f min total, %.1fs/point average.\n', ...
    numel(phiGrid_s), toc(ticPhiSweep)/60, toc(ticPhiSweep)/numel(phiGrid_s));
okv = [Rsweep.ok];
fh_sweep = figure('Name','Fig_Sens_Phi_ContinuousSweep','Position',[80 80 900 700]);
set(fh_sweep, 'Renderer', 'painters');
subplot(2,1,1); hold on; grid on;
plot(phiGrid_s(okv), [Rsweep(okv).peak_spread_bps], 'o-','LineWidth',1.4,'Color',[0 0.45 0.74]);
xlabel('\phi'); ylabel('bps'); title('Peak sovereign-spread response vs \phi', 'Interpreter','tex', 'FontSize',12, 'FontWeight','bold');
xlim([-0.02 0.52]); set(gca,'XTick',0:0.05:0.5);
subplot(2,1,2); hold on; grid on;
plot(phiGrid_s(okv), [Rsweep(okv).impact_share_pct], 's-','LineWidth',1.4,'Color',[0.85 0.33 0.10]);
xlabel('\phi'); ylabel('%'); title('Impact-period leverage response as share of peak, vs \phi', 'Interpreter','tex', 'FontSize',12, 'FontWeight','bold');
xlim([-0.02 0.52]); set(gca,'XTick',0:0.05:0.5);
drawnow;
try
    savefig(fh_sweep, 'graphics/Fig_Sens_Phi_ContinuousSweep.fig');
    exportgraphics(fh_sweep, 'graphics/Fig_Sens_Phi_ContinuousSweep.png', 'Resolution', 150);
catch ME
    fprintf(2, '  [WARNING] Fig_Sens_Phi_ContinuousSweep: figure export failed (%s) -- numeric results are unaffected, only this PNG/.fig is missing.\n', ME.message);
end
if isvalid(fh_sweep), close(fh_sweep); end

Phi=phiGrid_s(:); Ok=okv(:); PeakSpreadBps=[Rsweep.peak_spread_bps]'; ImpactLev=[Rsweep.impact_lev]';
ImpactSharePct=[Rsweep.impact_share_pct]'; nInf=[Rsweep.n_inf]';
writetable(table(Phi,Ok,nInf,PeakSpreadBps,ImpactLev,ImpactSharePct), 'tables/table_phi_sweep.csv');

M_.params = baseline_params;
steady;
stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
fprintf('\n[sensitivity.inc] Sensitivity I (phi) done.\n');

%==========================================================================
%  INTERACTION -- phi (home bias) x Deltab (sovereign haircut)
%==========================================================================
phiGrid_int    = [0, 0.03, 0.10, 0.20, 0.50];
deltabGrid_int = [0.20, 0.30, 0.37, 0.45, 0.55];
PeakSpreadGrid = NaN(numel(deltabGrid_int), numel(phiGrid_int));
ImpactShareGrid = NaN(numel(deltabGrid_int), numel(phiGrid_int));
OkGrid = false(numel(deltabGrid_int), numel(phiGrid_int));

for ip = 1:numel(phiGrid_int)
    for id = 1:numel(deltabGrid_int)
        try
            set_param_value('phi', phiGrid_int(ip));
            set_param_value('Deltab', deltabGrid_int(id));
            steady;
            stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
            [g,nm] = local_compute_girf(M_, options_, oo_.dr, 'etheta', shockSize, nIrf, korder, burnin, bpsVars);
            jLev = strcmp(nm,'lev'); jSpread = strcmp(nm,'spread');
            lev_path = g(jLev,:);
            [~, peakIdx] = max(abs(lev_path));
            PeakSpreadGrid(id,ip)  = max(abs(g(jSpread,:)));
            ImpactShareGrid(id,ip) = 100*abs(lev_path(1))/abs(lev_path(peakIdx));
            OkGrid(id,ip) = true;
        catch ME
            fprintf(2, '  interaction FAILED at phi=%.4g, Deltab=%.4g: %s\n', phiGrid_int(ip), deltabGrid_int(id), ME.message);
        end
    end
end

fh_int = figure('Name','Fig_Sens_PhiDeltab_Interaction','Position',[80 80 1200 520]);
set(fh_int, 'Renderer', 'painters');
subplot(1,2,1);
imagesc(phiGrid_int, deltabGrid_int, PeakSpreadGrid); axis xy; colorbar;
xlabel('\phi'); ylabel('\Delta^b'); title('Peak sovereign-spread response (bps)', 'Interpreter','tex', 'FontSize',12, 'FontWeight','bold');
set(gca,'XTick',phiGrid_int,'YTick',deltabGrid_int);
subplot(1,2,2);
imagesc(phiGrid_int, deltabGrid_int, ImpactShareGrid); axis xy; colorbar;
xlabel('\phi'); ylabel('\Delta^b'); title('Impact-period leverage share of peak (%)', 'Interpreter','tex', 'FontSize',12, 'FontWeight','bold');
set(gca,'XTick',phiGrid_int,'YTick',deltabGrid_int);
drawnow;
try
    savefig(fh_int, 'graphics/Fig_Sens_PhiDeltab_Interaction.fig');
    exportgraphics(fh_int, 'graphics/Fig_Sens_PhiDeltab_Interaction.png', 'Resolution', 150);
catch ME
    fprintf(2, '  [WARNING] Fig_Sens_PhiDeltab_Interaction: figure export failed (%s) -- numeric results are unaffected, only this PNG/.fig is missing.\n', ME.message);
end
if isvalid(fh_int), close(fh_int); end

writetable(array2table(PeakSpreadGrid, 'VariableNames', matlab.lang.makeValidName(string(phiGrid_int)), ...
    'RowNames', matlab.lang.makeValidName(string(deltabGrid_int))), 'tables/table_phi_deltab_peakspread.csv', 'WriteRowNames', true);
writetable(array2table(ImpactShareGrid, 'VariableNames', matlab.lang.makeValidName(string(phiGrid_int)), ...
    'RowNames', matlab.lang.makeValidName(string(deltabGrid_int))), 'tables/table_phi_deltab_impactshare.csv', 'WriteRowNames', true);

M_.params = baseline_params;
steady;
stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
fprintf('[sensitivity.inc] Interaction (phi x Deltab) done: Fig_Sens_PhiDeltab_Interaction.\n');

%==========================================================================
%  SENSITIVITY II.A -- price stickiness zeta
%==========================================================================
zetaScen = [0.4, 0.5, 0.6, 0.7, 0.8];   % 0.6 is baseline
Rzeta = struct();
for s = 1:numel(zetaScen)
    set_param_value('zeta', zetaScen(s));
    steady;
    stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
    [g,nm] = local_compute_girf(M_, options_, oo_.dr, 'etheta', shockSize, nIrf, korder, burnin, bpsVars);
    Rzeta(s).names = nm; Rzeta(s).girf = g;
    Rzeta(s).label = sprintf('\\zeta=%.2g%s', zetaScen(s), local_tern_str(zetaScen(s)==0.6,' (baseline)',''));
end
local_plot_multi_panel({Rzeta.label}, num2cell(Rzeta), bpsVars, nIrf, plotVars_baseline_A, ...
    'Fig_Sens_Zeta', 'SENSITIVITY: price stickiness \zeta', shockSize, korder, 'graphics', colorSet, styleSet);

M_.params = baseline_params;
steady;
stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
fprintf('[sensitivity.inc] Sensitivity II (zeta) done.\n');

%==========================================================================
%  SENSITIVITY III.A -- EIS (via psitilde; psi/chi recompute automatically)
%==========================================================================
eisScen = [2, 0.5];   % psitilde values: 2=baseline(EIS=0.5, Isore-Szczerbowicz), 0.5=EIS=2.0 (Gourio 2012)
REis = struct();
for s = 1:numel(eisScen)
    set_param_value('psitilde', eisScen(s));
    steady;
    stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
    [g,nm] = local_compute_girf(M_, options_, oo_.dr, 'etheta', shockSize, nIrf, korder, burnin, bpsVars);
    REis(s).names = nm; REis(s).girf = g;
    REis(s).label = sprintf('EIS=%.2g (psitilde=%.2g)', 1/eisScen(s), eisScen(s));
end
local_plot_multi_panel({REis.label}, num2cell(REis), bpsVars, nIrf, plotVars_baseline_A, ...
    'Fig_Sens_EIS', 'SENSITIVITY: elasticity of intertemporal substitution', shockSize, korder, 'graphics', colorSet, styleSet);

M_.params = baseline_params;
steady;
stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
fprintf('[sensitivity.inc] Sensitivity III (EIS) done.\n');

%==========================================================================
%  SENSITIVITY IV.A & V.A: Deltab (sovereign haircut) and gamma (risk aversion)
%==========================================================================
deltabScen = [0.25, 0.37, 0.50];   % 0.37 is baseline (Cruces-Trebesch)
RDeltab = struct();
for s = 1:numel(deltabScen)
    set_param_value('Deltab', deltabScen(s));
    steady;
    stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
    [g,nm] = local_compute_girf(M_, options_, oo_.dr, 'etheta', shockSize, nIrf, korder, burnin, bpsVars);
    RDeltab(s).names = nm; RDeltab(s).girf = g;
    RDeltab(s).label = sprintf('\\Delta^b=%.2g%s', deltabScen(s), local_tern_str(deltabScen(s)==0.37,' (baseline)',''));
end
local_plot_multi_panel({RDeltab.label}, num2cell(RDeltab), bpsVars, nIrf, plotVars_baseline_B, ...
    'Fig_Sens_Deltab', 'SENSITIVITY: sovereign haircut \Delta^b', shockSize, korder, 'graphics', colorSet(1:3), styleSet(1:3));

M_.params = baseline_params;
steady;
stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);

gammaScen = [2, 3.8, 4];   % 3.8 is baseline; 2-4 is Barro (2008)'s own reported CI
Rgamma = struct();
for s = 1:numel(gammaScen)
    set_param_value('gamma', gammaScen(s));
    steady;
    stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
    [g,nm] = local_compute_girf(M_, options_, oo_.dr, 'etheta', shockSize, nIrf, korder, burnin, bpsVars);
    Rgamma(s).names = nm; Rgamma(s).girf = g;
    Rgamma(s).label = sprintf('\\gamma=%.2g%s', gammaScen(s), local_tern_str(gammaScen(s)==3.8,' (baseline)',''));
end
local_plot_multi_panel({Rgamma.label}, num2cell(Rgamma), bpsVars, nIrf, plotVars_baseline_A, ...
    'Fig_Sens_Gamma', 'SENSITIVITY: risk aversion \gamma (Barro 2008 90% CI: 2-4)', shockSize, korder, 'graphics', colorSet(1:3), styleSet(1:3));

M_.params = baseline_params;
steady;
stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
fprintf('[sensitivity.inc] Additional (Deltab, gamma) done.\n');

% Moved here from right after the phi/interaction sweeps -- Rzeta, REis,
% RDeltab, Rgamma don't exist until their own blocks above have run, so
% saving this earlier crashed with "Variable 'Rzeta' not found."
save('tables/sensitivity_results.mat', 'Rphi','Rsweep','Rzeta','REis','RDeltab','Rgamma', ...
    'phiGrid_int','deltabGrid_int','PeakSpreadGrid','ImpactShareGrid','OkGrid');
fprintf('[sensitivity.inc] All sensitivity results saved to tables/sensitivity_results.mat\n');
