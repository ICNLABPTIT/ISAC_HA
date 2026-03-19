function T = step8_tradeoff(varargin)
%STEP8_TRADEOFF Protocol B: NMSE vs update-rate vs complexity.
%
% Example:
%  T = step8_tradeoff('snr_db',10,'mode','resol','scales',[0.5 1 2 4], ...
%                     'T',200,'trials',10,'seed',0,'out_csv','tradeoff.csv');

p = inputParser;
addParameter(p,'snr_db',10);
addParameter(p,'mode','resol'); % 'resol' or 'bins'
addParameter(p,'scales',[0.5 1 2 4]);
addParameter(p,'T',200);
addParameter(p,'trials',10);
addParameter(p,'seed',0);
addParameter(p,'tau_jitter_s',2e-9);
addParameter(p,'fd_jitter_hz',50.0);
addParameter(p,'p_jump',0.05);
addParameter(p,'k_inv',1.0);
addParameter(p,'out_csv','step8_tradeoff.csv');
parse(p,varargin{:});
args = p.Results;

cfg = ofdm_config();
rng(args.seed,'twister');

rows = [];
for s = args.scales(:).'
    nmse_all = zeros(args.trials,1);
    upd_all  = zeros(args.trials,1);
    comp_all = zeros(args.trials,1);

    for k = 1:args.trials
        seed_k = randi(2^31-1);
        out = simulate_update_loop(args.snr_db, args.mode, s, args.T, seed_k, ...
            args.tau_jitter_s, args.fd_jitter_hz, args.p_jump, args.k_inv);
        nmse_all(k) = mean(out.nmse);
        upd_all(k)  = mean(out.update);
        comp_all(k) = mean(out.complexity);
    end

    rows = [rows; {args.mode, s, args.snr_db, args.T, args.trials, ...
        mean(nmse_all), 10*log10(mean(nmse_all)), mean(upd_all), mean(comp_all), ...
        std(nmse_all), std(upd_all), std(comp_all)}]; %#ok<AGROW>
end

T = cell2table(rows, 'VariableNames', ...
    {'mode','scale','snr_db','T_intervals','trials','nmse_mean','nmse_db_mean', ...
     'update_rate_mean','complexity_mean','nmse_std','update_rate_std','complexity_std'});

writetable(T, args.out_csv);
disp(T);
fprintf('Saved: %s\n', args.out_csv);

end

function out = simulate_update_loop(snr_db, mode, scale, T_intervals, seed, tau_jitter_s, fd_jitter_hz, p_jump, k_inv)
cfg = ofdm_config();
rng(seed,'twister');

% generate a single channel evolution (fair comparison within one run)
ch = make_case_study_channel(seed+123);
channels = cell(T_intervals,1);
channels{1} = ch;
for t = 2:T_intervals
    channels{t} = drift_channel(channels{t-1}, tau_jitter_s, fd_jitter_hz, p_jump, seed+t);
end

sigma2 = 10^(-snr_db/10);
prev_sets = [];
W_F = [];
W_T = [];

nmse = zeros(T_intervals,1);
update = zeros(T_intervals,1);
complexity = zeros(T_intervals,1);

for t = 1:T_intervals
    H_true = channel_cfr(channels{t}, cfg);
    [Hp_ls,~,~,~] = pilot_ls(H_true, cfg, snr_db, seed+1000+t);
    [tau_hat, fd_hat, ~] = sensing_2dfft(Hp_ls, cfg, 3, false);

    % tolerance selection
    switch mode
        case 'resol'
            CF = (scale * cfg.tau_resol) * ones(3,1);
            CT = (scale * cfg.fd_resol)  * ones(3,1);
        case 'bins'
            CF = (scale * cfg.tau_bin) * ones(3,1);
            CT = (scale * cfg.fd_bin)  * ones(3,1);
        otherwise
            error('mode must be resol or bins');
    end

    do_upd = need_update(tau_hat, fd_hat, prev_sets) || isempty(W_F) || isempty(W_T);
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
