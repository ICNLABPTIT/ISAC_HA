function T = step8_fig5(varargin)
%STEP8_FIG5 Protocol A: TF impact with controlled sensing error in bins.
%
% Example:
%  T = step8_fig5('snr_db',10,'tf_bins',[1 2 4 6 8 10 12 16], ...
%                 'err_bins',5,'trials',50,'seed',0,'out_csv','fig5_like.csv');

p = inputParser;
addParameter(p,'snr_db',10);
addParameter(p,'tf_bins',[1 2 4 6 8 10 12 16]);
addParameter(p,'err_bins',5);
addParameter(p,'trials',50);
addParameter(p,'seed',0);
addParameter(p,'out_csv','step8_fig5.csv');
addParameter(p,'random_sign',true);
parse(p,varargin{:});
args = p.Results;

cfg = ofdm_config();
rng(args.seed,'twister');

rows = [];
for TF = args.tf_bins(:).'
    CF = (TF * cfg.tau_bin) * ones(3,1);
    CT = (TF * cfg.fd_bin)  * ones(3,1);

    nmse_list = zeros(args.trials,1);
    for k = 1:args.trials
        seed_k = randi(2^31-1);
        nmse_list(k) = single_snapshot_nmse(args.snr_db, CF, CT, seed_k, args.err_bins, args.random_sign);
    end

    rows = [rows; {TF, args.err_bins, args.snr_db, mean(nmse_list), 10*log10(mean(nmse_list)), std(nmse_list)}]; %#ok<AGROW>
end

T = cell2table(rows, 'VariableNames', {'TF_bins','err_bins','snr_db','nmse_mean','nmse_db_mean','nmse_std'});
writetable(T, args.out_csv);
disp(T);
fprintf('Saved: %s\n', args.out_csv);

end

function v = single_snapshot_nmse(snr_db, CF, CT, seed, err_bins, random_sign)
cfg = ofdm_config();
rng(seed,'twister');

ch = make_case_study_channel(seed+1);
H_true = channel_cfr(ch, cfg);

[Hp_ls,~,~,~] = pilot_ls(H_true, cfg, snr_db, seed+2);
[tau_hat, fd_hat, ~] = sensing_2dfft(Hp_ls, cfg, numel(CF), false);

% inject controlled sensing error in bins
tau_off = err_bins * cfg.tau_bin;
fd_off  = err_bins * cfg.fd_bin;
if random_sign
    s_tau = sign(randn(size(tau_hat)));
    s_fd  = sign(randn(size(fd_hat)));
else
    s_tau = ones(size(tau_hat));
    s_fd  = ones(size(fd_hat));
end
tau_hat = tau_hat + s_tau .* tau_off;
fd_hat  = fd_hat  + s_fd  .* fd_off;

sigma2 = 10^(-snr_db/10);
[W_F, W_T] = build_W_filters(tau_hat, fd_hat, CF, CT, sigma2, cfg);
H_hat = lmmse_2x1d(Hp_ls, W_F, W_T);

v = nmse_scalar(H_hat, H_true);
end
