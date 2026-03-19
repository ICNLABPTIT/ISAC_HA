function T = step8_compare_baseline_vs_HA(varargin)
%STEP8_COMPARE_BASELINE_VS_HA Compare baseline fixed tolerance vs paper-HA across kappa.
%
% Output table includes both policies:
%   - baseline: fixed tolerance + set-membership update-check (need_update + sets)
%   - ha: paper-HA tolerance adaptation + margin update rule (need_update_ha)
%
% Example:
%  T = step8_compare_baseline_vs_HA('snr_db',10,'T',200,'trials',10,'seed',0, ...
%        'baseline_mode','resol','baseline_scale',1.0, ...
%        'kappas',[0.2 0.5 0.8], 'out_csv','compare.csv');

p = inputParser;
addParameter(p,'snr_db',10);
addParameter(p,'T',200);
addParameter(p,'trials',10);
addParameter(p,'seed',0);

addParameter(p,'baseline_mode','resol'); % 'resol' or 'bins'
addParameter(p,'baseline_scale',1.0);

addParameter(p,'kappas',[0.2 0.5 0.8 1.0]);
addParameter(p,'ha_params',struct());

addParameter(p,'tau_jitter_s',2e-9);
addParameter(p,'fd_jitter_hz',50.0);
addParameter(p,'p_jump',0.05);
addParameter(p,'k_inv',1.0);

addParameter(p,'out_csv','step8_compare.csv');
parse(p,varargin{:});
args = p.Results;

rng(args.seed,'twister'); %#ok<NASGU>

rows = {};
for kappa = args.kappas(:).'
    nmse_b = zeros(args.trials,1); upd_b = zeros(args.trials,1); comp_b = zeros(args.trials,1);
    nmse_h = zeros(args.trials,1); upd_h = zeros(args.trials,1); comp_h = zeros(args.trials,1);

    for tr = 1:args.trials
        seed_tr = randi(2^31-1);

        outB = simulate_baseline(args.snr_db, args.baseline_mode, args.baseline_scale, args.T, seed_tr, ...
            args.tau_jitter_s, args.fd_jitter_hz, args.p_jump, args.k_inv);

        outH = simulate_ha(args.snr_db, kappa, args.T, seed_tr, ...
            args.tau_jitter_s, args.fd_jitter_hz, args.p_jump, args.k_inv, args.ha_params);

        nmse_b(tr) = mean(outB.nmse); upd_b(tr) = mean(outB.update); comp_b(tr) = mean(outB.complexity);
        nmse_h(tr) = mean(outH.nmse); upd_h(tr) = mean(outH.update); comp_h(tr) = mean(outH.complexity);
    end

    rows(end+1,:) = {'baseline', kappa, args.baseline_mode, args.baseline_scale, args.snr_db, args.T, args.trials, ...
        mean(nmse_b), 10*log10(mean(nmse_b)), mean(upd_b), mean(comp_b)}; %#ok<AGROW>
    rows(end+1,:) = {'ha', kappa, args.baseline_mode, args.baseline_scale, args.snr_db, args.T, args.trials, ...
        mean(nmse_h), 10*log10(mean(nmse_h)), mean(upd_h), mean(comp_h)}; %#ok<AGROW>
end

T = cell2table(rows, 'VariableNames', ...
    {'policy','kappa','baseline_mode','baseline_scale','snr_db','T_intervals','trials', ...
     'nmse_mean','nmse_db_mean','update_rate_mean','complexity_mean'});

writetable(T, args.out_csv);
disp(T);
fprintf('Saved: %s\n', args.out_csv);

end

function out = simulate_baseline(snr_db, mode, scale, T_intervals, seed, tau_jitter_s, fd_jitter_hz, p_jump, k_inv)
cfg = ofdm_config();
rng(seed,'twister');

ch0 = make_case_study_channel(seed+123);
channels = cell(T_intervals,1);
channels{1} = ch0;
for t = 2:T_intervals
    channels{t} = drift_channel(channels{t-1}, tau_jitter_s, fd_jitter_hz, p_jump, seed+t);
end

sigma2 = 10^(-snr_db/10);
prev_sets = [];
W_F = []; W_T = [];

nmse = zeros(T_intervals,1);
update = zeros(T_intervals,1);
complexity = zeros(T_intervals,1);

for t = 1:T_intervals
    H_true = channel_cfr(channels{t}, cfg);
    [Hp_ls,~,~,~] = pilot_ls(H_true, cfg, snr_db, seed+1000+t);
    [tau_hat, fd_hat, ~] = sensing_2dfft(Hp_ls, cfg, 3, false);

    switch lower(mode)
        case 'resol'
            CF = (scale * cfg.tau_resol) * ones(3,1);
            CT = (scale * cfg.fd_resol)  * ones(3,1);
        case 'bins'
            CF = (scale * cfg.tau_bin) * ones(3,1);
            CT = (scale * cfg.fd_bin)  * ones(3,1);
        otherwise
            error('baseline_mode must be resol or bins');
    end

    do_upd = isempty(W_F) || isempty(W_T) || need_update(tau_hat, fd_hat, prev_sets);
    if do_upd
        [W_F, W_T] = build_W_filters(tau_hat, fd_hat, CF, CT, sigma2, cfg);
        prev_sets = make_sets(tau_hat, fd_hat, CF, CT);
        update(t) = 1;
    end

    H_hat = lmmse_2x1d(Hp_ls, W_F, W_T);
    nmse(t) = nmse_scalar(H_hat, H_true);
    complexity(t) = complexity_proxy_paper(cfg, do_upd, k_inv);
end

out.nmse = nmse;
out.update = update;
out.complexity = complexity;
end

function out = simulate_ha(snr_db, kappa, T_intervals, seed, tau_jitter_s, fd_jitter_hz, p_jump, k_inv, ha_params)
cfg = ofdm_config();
rng(seed,'twister');

ch0 = make_case_study_channel(seed+123);
channels = cell(T_intervals,1);
channels{1} = ch0;
for t = 2:T_intervals
    channels{t} = drift_channel(channels{t-1}, tau_jitter_s, fd_jitter_hz, p_jump, seed+t);
end

sigma2 = 10^(-snr_db/10);
W_F = []; W_T = [];
tau_prev = []; fd_prev = [];

nmse = zeros(T_intervals,1);
update = zeros(T_intervals,1);
complexity = zeros(T_intervals,1);

for t = 1:T_intervals
    H_true = channel_cfr(channels{t}, cfg);
    [Hp_ls,~,~,~] = pilot_ls(H_true, cfg, snr_db, seed+1000+t);
    [tau_hat, fd_hat, ~] = sensing_2dfft(Hp_ls, cfg, 3, false);

    [CF, CT, rho, ~] = ha_atu_module(tau_hat, fd_hat, tau_prev, fd_prev, kappa, cfg, ha_params);
    do_upd = isempty(W_F) || isempty(W_T) || need_update_ha(tau_hat, fd_hat, tau_prev, fd_prev, CF, CT, rho);

    if do_upd
        [W_F, W_T] = build_W_filters(tau_hat, fd_hat, CF, CT, sigma2, cfg);
        tau_prev = tau_hat;
        fd_prev  = fd_hat;
        update(t) = 1;
    end

    H_hat = lmmse_2x1d(Hp_ls, W_F, W_T);
    nmse(t) = nmse_scalar(H_hat, H_true);
    complexity(t) = complexity_proxy_paper(cfg, do_upd, k_inv);
end

out.nmse = nmse;
out.update = update;
out.complexity = complexity;
end
