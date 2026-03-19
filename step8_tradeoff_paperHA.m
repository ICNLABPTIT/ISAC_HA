function T = step8_tradeoff_paperHA(varargin)
%STEP8_TRADEOFF_PAPERHA Step 8 (Paper-HA): NMSE vs update-rate vs complexity by sweeping kappa.
%
% Uses:
%   - HA-ATU (Algorithm): ha_atu_module() -> CF,CT,rho
%   - HA update rule: need_update_ha()
%   - Update when UpdateFlag=1, else reuse W_F,W_T
%
% Example:
%  T = step8_tradeoff_paperHA('snr_db',10,'kappas',[0.2 0.5 0.8], ...
%        'T',200,'trials',10,'seed',0,'out_csv','tradeoff_kappa.csv', ...
%        'ha_params', struct('ref_mode','bin','base_mode','resol', ...
%                            'eta_min',0.5,'eta_max',4.0,'rho_min',0,'rho_max',0.5, ...
%                            'alpha',0.5,'theta',0.5,'normalize_centers',false));

p = inputParser;
addParameter(p,'snr_db',10);
addParameter(p,'kappas',[0.2 0.4 0.6 0.8 1.0]);
addParameter(p,'T',200);
addParameter(p,'trials',10);
addParameter(p,'seed',0);
addParameter(p,'tau_jitter_s',2e-9);
addParameter(p,'fd_jitter_hz',50.0);
addParameter(p,'p_jump',0.05);
addParameter(p,'k_inv',1.0);
addParameter(p,'ha_params',struct());
addParameter(p,'out_csv','step8_tradeoff_paperHA.csv');
parse(p,varargin{:});
args = p.Results;

rng(args.seed,'twister'); %#ok<NASGU>

rows = {};
for kappa = args.kappas(:).'
    nmse_all = zeros(args.trials,1);
    upd_all  = zeros(args.trials,1);
    comp_all = zeros(args.trials,1);

    for tr = 1:args.trials
        seed_tr = randi(2^31-1);
        out = simulate_update_loop_paperHA(args.snr_db, kappa, args.T, seed_tr, ...
            args.tau_jitter_s, args.fd_jitter_hz, args.p_jump, args.k_inv, args.ha_params);
        nmse_all(tr) = mean(out.nmse);
        upd_all(tr)  = mean(out.update);
        comp_all(tr) = mean(out.complexity);
    end

    rows(end+1,:) = {kappa, args.snr_db, args.T, args.trials, ...
        mean(nmse_all), 10*log10(mean(nmse_all)), mean(upd_all), mean(comp_all), ...
        std(nmse_all), std(upd_all), std(comp_all)}; %#ok<AGROW>
end

T = cell2table(rows, 'VariableNames', ...
    {'kappa','snr_db','T_intervals','trials','nmse_mean','nmse_db_mean', ...
     'update_rate_mean','complexity_mean','nmse_std','update_rate_std','complexity_std'});

writetable(T, args.out_csv);
disp(T);
fprintf('Saved: %s\n', args.out_csv);

end

function out = simulate_update_loop_paperHA(snr_db, kappa, T_intervals, seed, tau_jitter_s, fd_jitter_hz, p_jump, k_inv, ha_params)
cfg = ofdm_config();
rng(seed,'twister');

% One channel evolution per trial (fair within this trial)
ch0 = make_case_study_channel(seed+123);
channels = cell(T_intervals,1);
channels{1} = ch0;
for t = 2:T_intervals
    channels{t} = drift_channel(channels{t-1}, tau_jitter_s, fd_jitter_hz, p_jump, seed+t);
end

sigma2 = 10^(-snr_db/10);

W_F = [];
W_T = [];

nmse = zeros(T_intervals,1);
update = zeros(T_intervals,1);
complexity = zeros(T_intervals,1);

tau_prev = [];
fd_prev  = [];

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
