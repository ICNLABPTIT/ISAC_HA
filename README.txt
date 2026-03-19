MATLAB Reproduction Kit: OFDM ISAC sensing-assisted channel estimation (Steps 1-8)
-------------------------------------------------------------------------------

This folder contains MATLAB code that mirrors the Python reference implementation:
  - DMRS pilots uniformly scattered (Δsc=Δsym=8)
  - LS on pilots
  - Tailored sensing via 2D FFT periodogram on windowed LS pilots
  - Sensing-assisted LMMSE using two 1D filters (frequency then time)
  - Update-check + reuse coefficients
  - Step 8 ablations: (A) TF impact (Fig5-style) and (B) tradeoff (NMSE vs update-rate vs complexity)

REQUIREMENTS
  - MATLAB R2018b+ (base MATLAB is enough; no toolbox required).

QUICK START (recommended order)
  1) Add this folder to MATLAB path:
       addpath(genpath('matlab_isac_ha'));

  2) Run the step-by-step checkpoint runner (Steps 1-7):
       run_steps_1_to_7('snr_db',15,'seed',0,'Lhat',3,'use_ha',false,'T_loop',10);

     This prints and asserts the critical checkpoints:
       - Step 1: Np=198, Mp=7; tau_bin≈1.02ns; fd_bin≈13.70Hz
       - Step 2: alias-free inequalities < 0.5
       - Step 3: LS error mean≈0 and MSE≈sigma2
       - Step 4: peaks near [100,200,400]ns and [0,-1.87,3.73]kHz
       - Step 5: correlation matrices Hermitian; diag≈1
       - Step 6: NMSE + pilot-space correlation check
       - Step 7: update-rate + complexity proxy demo

  3) Run Step 8 (tradeoff):
       step8_tradeoff('snr_db',10,'mode','resol','scales',[0.5 1 2 4], ...
                      'T',200,'trials',10,'seed',0,'out_csv','tradeoff.csv');

  4) Run Step 8 (Fig5-style TF impact with controlled sensing error):
       step8_fig5('snr_db',10,'tf_bins',[1 2 4 6 8 10 12 16], ...
                 'err_bins',5,'trials',50,'seed',0,'out_csv','fig5_like.csv');

FILES OVERVIEW
  - ofdm_config.m                 (Step 1) Table I config + derived quantities
  - qpsk_symbols.m                unit-modulus QPSK pilots
  - make_case_study_channel.m     (Step 2) 3-path sparse channel
  - channel_cfr.m                 CFR H[n,m] generation
  - pilot_ls.m                    (Step 3) DMRS + LS
  - sensing_2dfft.m               (Step 4) 2D FFT periodogram + peak picking
  - build_rF.m / build_rT.m       (Step 5) 1D correlations
  - build_W_filters.m             (Step 6) compute W_F and W_T
  - lmmse_2x1d.m                  apply filters
  - make_sets.m / need_update.m   (Step 7) update rule
  - drift_channel.m               channel evolution for Step 7/8
  - complexity_proxy_paper.m      complexity proxy aligned with paper big-O
  - ha_semantics_7term.m          7-term quantitative semantics (α=β=θ=0.5)
  - ha_atu.m                      HA-based tolerance update (replaceable module)
  - run_steps_1_to_7.m            step runner with asserts
  - step8_tradeoff.m              Step 8 tradeoff ablation
  - step8_fig5.m                  Step 8 TF impact ablation

NOTES / COMMON PITFALLS
  - Doppler sign: after fftshift along Doppler axis, center bin index is (MPer/2+1).
    signed_bin = (c - (MPer/2+1)).
  - Transpose vs conjugate-transpose: paper uses W_T^T (non-conjugate). In MATLAB use .'
    not ' when applying W_T.


PAPER-STYLE HA-ATU (LaTeX Algorithm) SUPPORT
  - ha_atu_paper.m implements the 10–15 line HA_ATU(·) algorithm (no FIS).
  - ha_atu_module.m wraps it to produce CF/CT in seconds/Hz from (tau_hat,fd_hat) changes.
  - need_update_ha.m implements the HA-margin update rule.
To use in runner:
  run_steps_1_to_7('use_ha',true,'kappa',0.5);


STEP 8 (UPDATED): PAPER-HA ABLATIONS
  - step8_tradeoff_paperHA.m : sweep kappa to obtain NMSE vs update-rate vs complexity (HA policy).
  - step8_compare_baseline_vs_HA.m : compare baseline fixed tolerance against HA for same kappa sweep.


STEP 8 (NEW IN v3): GRID SWEEP + PARETO SET (PAPER-HA)
  - step8_grid_params_paperHA.m : sweep kappa, eta_min/max, rho_min/max and export Pareto set.
      Example:
        [T, Tp] = step8_grid_params_paperHA('snr_db',10,'T',200,'trials',20,'seed',0, ...
          'kappas',[0.2 0.5 0.8 1.0], 'eta_mins',[0.25 0.5 1.0], 'eta_maxs',[2 4 6], ...
          'rho_mins',[0 0.1], 'rho_maxs',[0.3 0.5 0.7], ...
          'ha_base', struct('ref_mode','bin','base_mode','resol','alpha',0.5,'theta',0.5,'normalize_centers',false), ...
          'out_csv','grid.csv','out_pareto_csv','pareto.csv');


NOTE (v3.1): This package includes a local hamming.m so it runs without Signal Processing Toolbox.


SANITY CHECK
  - check_tableI_params.m : verifies ofdm_config() matches Table I and prints derived bin/resolution widths.


PLOTTING (IEEE-STYLE)
  After generating grid.csv and pareto.csv:
    S = plot_tradeoff_figures('grid_csv','grid.csv','pareto_csv','pareto.csv','out_dir','figs');
  Outputs figs/*.pdf (vector) and figs/*.png (300 dpi).
