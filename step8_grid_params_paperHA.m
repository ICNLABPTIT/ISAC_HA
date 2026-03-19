function [T, Tpareto] = step8_grid_params_paperHA(varargin)
%STEP8_GRID_PARAMS_PAPERHA Step 8 (Paper-HA): grid sweep over (kappa, eta_min/max, rho_min/max).
%
% Objective: characterize NMSE vs update-rate vs complexity trade-off and export Pareto set.
% Minimization objectives:
%   - nmse_mean (lower better)
%   - update_rate_mean (lower better)
%   - complexity_mean (lower better)
%
% Example:
%  [T, Tp] = step8_grid_params_paperHA('snr_db',10,'T',200,'trials',20,'seed',0, ...
%        'kappas',[0.2 0.5 0.8 1.0], ...
%        'eta_mins',[0.25 0.5 1.0], 'eta_maxs',[2.0 4.0 6.0], ...
%        'rho_mins',[0 0.1], 'rho_maxs',[0.3 0.5 0.7], ...
%        'ha_base', struct('ref_mode','bin','base_mode','resol','alpha',0.5,'theta',0.5,'normalize_centers',false), ...
%        'out_csv','grid.csv','out_pareto_csv','pareto.csv');

p = inputParser;
addParameter(p,'snr_db',10);
addParameter(p,'T',200);
addParameter(p,'trials',20);
addParameter(p,'seed',0);

addParameter(p,'kappas',[0.2 0.4 0.6 0.8 1.0]);
addParameter(p,'eta_mins',[0.25 0.5 1.0]);
addParameter(p,'eta_maxs',[2.0 4.0 6.0]);
addParameter(p,'rho_mins',[0.0 0.1]);
addParameter(p,'rho_maxs',[0.3 0.5 0.7]);

addParameter(p,'tau_jitter_s',2e-9);
addParameter(p,'fd_jitter_hz',50.0);
addParameter(p,'p_jump',0.05);
addParameter(p,'k_inv',1.0);

addParameter(p,'ha_base',struct());
addParameter(p,'out_csv','step8_grid_params_paperHA.csv');
addParameter(p,'out_pareto_csv','step8_pareto_params_paperHA.csv');
parse(p,varargin{:});
args = p.Results;

% Pre-generate per-trial seeds for fairness across ALL parameter combinations
rng(args.seed,'twister');
trial_seeds = randi(2^31-1, args.trials, 1);

rows = {};
row_id = 0;

for kappa = args.kappas(:).'
    for eta_min = args.eta_mins(:).'
        for eta_max = args.eta_maxs(:).'
            if eta_max <= eta_min
                continue;
            end
            for rho_min = args.rho_mins(:).'
                for rho_max = args.rho_maxs(:).'
                    if rho_max < rho_min
                        continue;
                    end

                    nmse_all = zeros(args.trials,1);
                    upd_all  = zeros(args.trials,1);
                    comp_all = zeros(args.trials,1);

                    for tr = 1:args.trials
                        seed_tr = trial_seeds(tr);
                        ha_params = args.ha_base;
                        ha_params.eta_min = eta_min;
                        ha_params.eta_max = eta_max;
                        ha_params.rho_min = rho_min;
                        ha_params.rho_max = rho_max;

                        out = simulate_update_loop_paperHA(args.snr_db, kappa, args.T, seed_tr, ...
                            args.tau_jitter_s, args.fd_jitter_hz, args.p_jump, args.k_inv, ha_params);

                        nmse_all(tr) = mean(out.nmse);
                        upd_all(tr)  = mean(out.update);
                        comp_all(tr) = mean(out.complexity);
                    end

                    row_id = row_id + 1;
                    rows(row_id,:) = {row_id, kappa, eta_min, eta_max, rho_min, rho_max, args.snr_db, args.T, args.trials, ...
                        mean(nmse_all), 10*log10(mean(nmse_all)), mean(upd_all), mean(comp_all), ...
                        std(nmse_all), std(upd_all), std(comp_all)}; %#ok<AGROW>
                end
            end
        end
    end
end

T = cell2table(rows, 'VariableNames', ...
    {'id','kappa','eta_min','eta_max','rho_min','rho_max','snr_db','T_intervals','trials', ...
     'nmse_mean','nmse_db_mean','update_rate_mean','complexity_mean', ...
     'nmse_std','update_rate_std','complexity_std'});

is_front = pareto_front_3d(T.nmse_mean, T.update_rate_mean, T.complexity_mean);
T.is_pareto = is_front;

Tpareto = T(is_front,:);
Tpareto = sortrows(Tpareto, {'nmse_mean','update_rate_mean','complexity_mean'});

writetable(T, args.out_csv);
writetable(Tpareto, args.out_pareto_csv);

disp(T(1:min(height(T),10),:));
fprintf('Saved grid: %s (rows=%d)\n', args.out_csv, height(T));
fprintf('Saved pareto: %s (rows=%d)\n', args.out_pareto_csv, height(Tpareto));

end

function out = simulate_update_loop_paperHA(snr_db, kappa, T_intervals, seed, tau_jitter_s, fd_jitter_hz, p_jump, k_inv, ha_params)
cfg = ofdm_config();
rng(seed,'twister');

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
