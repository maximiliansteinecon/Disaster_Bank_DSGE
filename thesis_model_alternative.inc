% FILE III - thesis_model_alternative.inc
% Alternative I: this model, baseline calibration, monetary-policy shock only 
% Alternative II: this model's banking / entrepreneur/sovereign block, but with the core NK parameters reverted
% to Isore-Szczerbowicz (2017)'s own published calibration, disaster shock.

%==========================================================================
%  ALTERNATIVE I -- monetary-policy shock, this model's own calibration
%==========================================================================
mpShockSize = 0.0025;   % 25bp policy-rate surprise, standard VAR/DSGE size

nshk_m = M_.exo_nbr;
jshk_m = strcmp(M_.exo_names, 'er');

ex0_m    = zeros(burnin, nshk_m);
pathEM_m = simult_(M_, options_, oo_.dr.ys, oo_.dr, ex0_m, korder);
ergM_m   = pathEM_m(:, end);

y0_m   = repmat(ergM_m, 1, M_.maximum_lag);
exI_m  = zeros(nIrf, nshk_m);  exI_m(1, jshk_m) = mpShockSize;
ex0b_m = zeros(nIrf, nshk_m);
pShock_m = simult_(M_, options_, y0_m, oo_.dr, exI_m,  korder);
pBase_m  = simult_(M_, options_, y0_m, oo_.dr, ex0b_m, korder);
pShock_m = pShock_m(:, M_.maximum_lag+1:end);
pBase_m  = pBase_m(:,  M_.maximum_lag+1:end);

girf_altI = 100 * (pShock_m - pBase_m) ./ ergM_m;
for bv = 1:numel(bpsVars)
    jbv = strcmp(M_.endo_names, bpsVars{bv});
    if any(jbv)
        girf_altI(jbv,:) = 10000 * (pShock_m(jbv,:) - pBase_m(jbv,:));
    end
end

plotVars_altI = { ...
   'r',      'Nominal policy rate'; ...
   'pi',     'Inflation'; ...
   'y',      'Output'; ...
   'c',      'Consumption'; ...
   'i',      'Investment'; ...
   'L',      'Labour'; ...
   'w',      'Real wage'; ...
   'mc',     'Real marginal cost'; ...
   'Rf',     'Risk-free rate R^f'; ...
   'spread', 'Sovereign spread'; ...
   'lev',    'Bank leverage'; ...
   'Nb',     'Bank net worth N^b'};

local_plot_single_panel(M_.endo_names, girf_altI, plotVars_altI, bpsVars, nIrf, ...
    'Fig_AltI_MPShock', 'ALTERNATIVE I: monetary-policy shock only (+25bp), own calibration', ...
    mpShockSize, korder, 'graphics', 'monetary-policy');

save('tables/alternative_I_girf.mat', 'girf_altI', 'plotVars_altI', 'mpShockSize');
fprintf('\n[alternative.inc] Alternative I done: Fig_AltI_MPShock, tables/alternative_I_girf.mat\n');

%==========================================================================
%  ALTERNATIVE I-B -- disaster-risk shock met by a monetary-policy
%  response: does a plausible rate cut offset the contraction? Own
%  calibration, own compiled decision rule -- no parameter changes, just
%  a different shock vector into the same GIRF machinery.
%==========================================================================
mpResponseSize = -0.0025;   % 25bp EASING, same magnitude as Alternative I, opposite sign

nshk_c = M_.exo_nbr;
jtheta_c = strcmp(M_.exo_names, 'etheta');
jer_c    = strcmp(M_.exo_names, 'er');

ex0_c    = zeros(burnin, nshk_c);
pathEM_c = simult_(M_, options_, oo_.dr.ys, oo_.dr, ex0_c, korder);
ergM_c   = pathEM_c(:, end);
y0_c     = repmat(ergM_c, 1, M_.maximum_lag);

% disaster shock alone (identical construction to baseline.inc, redone
% here so this section does not depend on baseline.inc having run)
exI_disasterOnly = zeros(nIrf, nshk_c); exI_disasterOnly(1, jtheta_c) = shockSize;
% disaster shock + simultaneous policy-rate easing
exI_combined = exI_disasterOnly; exI_combined(1, jer_c) = mpResponseSize;
ex0b_c = zeros(nIrf, nshk_c);

pDisasterOnly = simult_(M_, options_, y0_c, oo_.dr, exI_disasterOnly, korder);
pCombined     = simult_(M_, options_, y0_c, oo_.dr, exI_combined,     korder);
pBase_c       = simult_(M_, options_, y0_c, oo_.dr, ex0b_c,           korder);
pDisasterOnly = pDisasterOnly(:, M_.maximum_lag+1:end);
pCombined     = pCombined(:,     M_.maximum_lag+1:end);
pBase_c       = pBase_c(:,       M_.maximum_lag+1:end);

girf_disasterOnly = 100 * (pDisasterOnly - pBase_c) ./ ergM_c;
girf_combined     = 100 * (pCombined     - pBase_c) ./ ergM_c;
for bv = 1:numel(bpsVars)
    jbv = strcmp(M_.endo_names, bpsVars{bv});
    if any(jbv)
        girf_disasterOnly(jbv,:) = 10000 * (pDisasterOnly(jbv,:) - pBase_c(jbv,:));
        girf_combined(jbv,:)     = 10000 * (pCombined(jbv,:)     - pBase_c(jbv,:));
    end
end

scenNamesC = {'Disaster-risk shock alone', sprintf('+ %.0fbp policy-rate easing response', abs(mpResponseSize)*10000)};
girfListC  = {struct('names',{M_.endo_names},'girf',girf_disasterOnly), struct('names',{M_.endo_names},'girf',girf_combined)};
local_plot_multi_panel(scenNamesC, girfListC, bpsVars, nIrf, plotVars_altI, ...
    'Fig_AltIB_CombinedShock', 'ALTERNATIVE I-B: disaster-risk shock, with and without a policy-rate easing response', ...
    shockSize, korder, 'graphics', {[0.85 0.33 0.10],[0.00 0.45 0.74]}, {'-','--'});

save('tables/alternative_IB_combined_girf.mat', 'girf_disasterOnly', 'girf_combined', 'mpResponseSize');
fprintf('[alternative.inc] Alternative I-B done: Fig_AltIB_CombinedShock, tables/alternative_IB_combined_girf.mat\n');

%==========================================================================
%  ALTERNATIVE II -- Isore-Szczerbowicz (2017) core calibration,
%  this thesis's own banking/entrepreneur/sovereign block kept ON,
%  disaster-risk shock.
%==========================================================================
% The banking/entrepreneur/sovereign block (Deltab, chie, premE, levE, 
% sigma_e, sprL, phi, sigma_b) has no Isore-Szczerbowicz counterpart 
% and stays at this thesis's own calibration in both alternatives.
isore_delta0  = 0.02;    % capital depreciation rate
isore_upsilon = 6;       % elasticity of substitution across varieties (nu)
isore_alpha   = 0.33;    % capital share
isore_muz     = 0.005;   % trend TFP growth (mu)
isore_phipi   = 1.6;     % Taylor rule: inflation response
isore_phiy    = 0.4;     % Taylor rule: output response
isore_rhor    = 0.85;    % interest-rate smoothing
isore_piss    = 1.005;   % gross inflation target
isore_beta0   = 0.99;    % subjective discount factor

try
    if any(isnan([isore_delta0, isore_upsilon, isore_alpha, isore_muz, ...
                  isore_phipi, isore_phiy, isore_rhor, isore_piss, isore_beta0]))
        error(['Alternative II placeholders not filled in yet -- set ' ...
               'isore_* values above from Isore & Szczerbowicz (2017) ' ...
               'before this section will run.']);
    end

    % ---- "own calibration" GIRF, computed HERE (not reused from
    % baseline.inc) while parameters are still at baseline, immediately
    % before the Isore swap below -- keeps this section self-contained
    % and guarantees it's the same calibration being compared against,
    % regardless of whether baseline.inc ran in this session.
    [girf_own, names_own] = local_compute_girf(M_, options_, oo_.dr, 'etheta', shockSize, nIrf, korder, burnin, bpsVars);

    set_param_value('delta0',  isore_delta0);
    set_param_value('upsilon', isore_upsilon);
    set_param_value('alpha',   isore_alpha);
    set_param_value('muz',     isore_muz);
    set_param_value('phipi',   isore_phipi);
    set_param_value('phiy',    isore_phiy);
    set_param_value('rhor',    isore_rhor);
    set_param_value('piss',    isore_piss);
    set_param_value('beta0',   isore_beta0);
    steady;
    stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);

    [girf_altII, names_altII] = local_compute_girf(M_, options_, oo_.dr, 'etheta', shockSize, nIrf, korder, burnin, bpsVars);

    % same variable list as the baseline panels, for direct visual comparison --
    % defined locally here (not reused from thesis_model_baseline.inc) so this
    % section does not depend on baseline.inc having run first.
    plotVars_baseline_A = { ...
       'theta',     'Disaster probability \theta'; ...
       'betatheta', 'Discount factor \beta(\theta)'; ...
       'y',         'Output'; ...
       'c',         'Consumption'; ...
       'i',         'Investment'; ...
       'L',         'Labour'; ...
       'w',         'Real wage'; ...
       'rkt',       'Real rental rate of capital'; ...
       'u',         'Capital utilisation'; ...
       'pi',        'Inflation'; ...
       'r',         'Nominal policy rate'; ...
       'mc',        'Real marginal cost'};
    plotVars_baseline_B = { ...
       'M',      'Stochastic discount factor M_{t,t+1}'; ...
       'Rf',     'Risk-free rate R^f'; ...
       'RS',     'Bank loan rate R^S'; ...
       'RK',     'Return on capital R^K'; ...
       'Ne',     'Entrepreneur net worth N^e'; ...
       'Nb',     'Bank net worth N^b'; ...
       'QbB',    'Sovereign bonds on bank books Q^bb^b'; ...
       'Qb',     'Sovereign bond price Q^b'; ...
       'Hb',     'Bond resilience H^b'; ...
       'Rb',     'Realised sovereign bond return R^b'; ...
       'spread', 'Sovereign spread'; ...
       'lev',    'Bank leverage (endogenous)'};

    scenNamesII = {'Own calibration (baseline)', 'Isore-Szczerbowicz (2017) core'};
    girfListII  = {struct('names',{names_own},'girf',girf_own), struct('names',{names_altII},'girf',girf_altII)};
    colorII = {[0.00 0.45 0.74], [0.85 0.33 0.10]};
    styleII = {'-', '--'};

    local_plot_multi_panel(scenNamesII, girfListII, bpsVars, nIrf, plotVars_baseline_A, ...
        'Fig_AltII_IsoreCalibration_RealEconomy', ...
        'ALTERNATIVE II: own calibration vs. Isore-Szczerbowicz (2017) core, both with this thesis''s banking block', ...
        shockSize, korder, 'graphics', colorII, styleII);
    local_plot_multi_panel(scenNamesII, girfListII, bpsVars, nIrf, plotVars_baseline_B, ...
        'Fig_AltII_IsoreCalibration_Financial', ...
        'ALTERNATIVE II: own calibration vs. Isore-Szczerbowicz (2017) core, both with this thesis''s banking block', ...
        shockSize, korder, 'graphics', colorII, styleII);

    save('tables/alternative_II_girf.mat', 'girf_own', 'girf_altII', 'names_own', 'names_altII');
    fprintf('[alternative.inc] Alternative II done: Fig_AltII_IsoreCalibration_*.\n');
catch ME
    fprintf(2, '\n[alternative.inc] Alternative II SKIPPED: %s\n', ME.message);
end

% ---- restore baseline calibration before the next .inc file runs --------
M_.params = baseline_params;
steady;
stoch_simul(order=3, pruning, irf=0, periods=0, replic=1, nograph);
