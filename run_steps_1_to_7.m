function run_steps_1_to_7(varargin)
%RUN_STEPS_1_TO_7 Step-by-step runner with asserts (Steps 1-7).
%
% Example:
%   run_steps_1_to_7('snr_db',15,'seed',0,'Lhat',3,'use_ha',false,'T_loop',10);

p = inputParser;
addParameter(p,'snr_db',20);
addParameter(p,'seed',0);
addParameter(p,'Lhat',3);
addParameter(p,'use_ha',false);
addParameter(p,'kappa',0.5);
addParameter(p,'ha_params',struct());
addParameter(p,'T_loop',50);
parse(p,varargin{:});
args = p.Results;

cfg = ofdm_config();
rng(args.seed,'twister');

fprintf('\n=== Step 1: OFDM + DMRS setup (Table I) ===\n');
fprintf('N,M = %d,%d | Δf=%.0f Hz | T_o=%.2e s\n', cfg.N, cfg.M, cfg.delta_f_hz, cfg.T_o_s);
fprintf('Δsc,Δsym = %d,%d\n', cfg.delta_sc, cfg.delta_sym);
fprintf('Np,Mp = %d,%d | pilots=%d\n', cfg.Np, cfg.Mp, cfg.Np*cfg.Mp);
assert(cfg.Np==198 && cfg.Mp==7, 'Pilot grid size mismatch (expected Np=198, Mp=7).');

fprintf('tau_bin = %.3e s (%.3f ns)\n', cfg.tau_bin, cfg.tau_bin*1e9);
fprintf('fd_bin  = %.3f Hz\n', cfg.fd_bin);
assert(abs(cfg.tau_bin*1e9 - 1.02) < 0.10, 'Delay bin width off (check Δsc*Δf*NPer).');
assert(abs(cfg.fd_bin - 13.70) < 1.50, 'Doppler bin width off (check Δsym*T_o*MPer).');

fprintf('\n=== Step 2: 3-path sparse channel + alias-free check ===\n');
ch = make_case_study_channel(args.seed);
tau_max = max(ch.tau_s);
fd_max  = max(abs(ch.fd_hz));
lhs_tau = tau_max * cfg.delta_sc * cfg.delta_f_hz;
lhs_fd  = fd_max  * cfg.delta_sym * cfg.T_o_s;
fprintf('tau_max*Δsc*Δf = %.3f (<0.5 ? %d)\n', lhs_tau, lhs_tau<0.5);
fprintf('fd_max*Δsym*T_o = %.3f (<0.5 ? %d)\n', lhs_fd, lhs_fd<0.5);
assert(lhs_tau < 0.5 && lhs_fd < 0.5, 'Alias-free condition violated.');

H_true = channel_cfr(ch, cfg);
assert(all(size(H_true)==[cfg.N cfg.M]), 'H_true shape mismatch.');

fprintf('\n=== Step 3: DMRS + LS on pilots ===\n');
[Hp_ls,~,~,Hp_true] = pilot_ls(H_true, cfg, args.snr_db, args.seed+1);
assert(all(size(Hp_ls)==[cfg.Np cfg.Mp]), 'Hp_ls shape mismatch.');
E = Hp_ls - Hp_true;
sigma2 = 10^(-args.snr_db/10);
fprintf('mean(E)=%.3e%+.3ei\n', real(mean(E(:))), imag(mean(E(:))));
fprintf('mse(E)=%.3e (expected ~%.3e)\n', mean(abs(E(:)).^2), sigma2);
assert(abs(mean(E(:))) < 0.05, 'LS error mean too large (check LS/noise).');

fprintf('\n=== Step 4: Tailored sensing (2D FFT) + peaks ===\n');
[tau_hat, fd_hat, ~] = sensing_2dfft(Hp_ls, cfg, args.Lhat, false);
for i = 1:args.Lhat
    fprintf('peak %d: tau_hat=%.3f ns, fd_hat=%.3f kHz\n', i, tau_hat(i)*1e9, fd_hat(i)/1e3);
end

fprintf('\n=== Step 5: Correlations + Hermitian checks ===\n');
if args.use_ha
    [CF, CT, rho, dbg] = ha_atu_module(tau_hat, fd_hat, [], [], args.kappa, cfg, args.ha_params);
    fprintf('Using PAPER-HA-ATU: kappa=%.2f, rho=%.3f
', args.kappa, rho);
    fprintf('HA terms (F): %s, (T): %s
', dbg.terms{dbg.uF(1)}, dbg.terms{dbg.uT(1)});
else
    CF = cfg.tau_resol * ones(args.Lhat,1);
    CT = cfg.fd_resol  * ones(args.Lhat,1);
    fprintf('Baseline CF=tau_resol, CT=fd_resol\n');
end

Kf = cfg.pilot_sc_idx(:) - cfg.pilot_sc_idx(:).';
Kt = cfg.pilot_sym_idx(:) - cfg.pilot_sym_idx(:).';
Rfhphp = build_rF(Kf, tau_hat, CF, cfg);
Rthphp = build_rT(Kt, fd_hat, CT, cfg);

hermF = max(max(abs(Rfhphp - Rfhphp')));
hermT = max(max(abs(Rthphp - Rthphp')));
fprintf('Hermitian max error (F)=%.3e\n', hermF);
fprintf('Hermitian max error (T)=%.3e\n', hermT);
fprintf('mean diag (F)=%.6f, (T)=%.6f\n', mean(real(diag(Rfhphp))), mean(real(diag(Rthphp))));
assert(hermF < 1e-8 && hermT < 1e-8, 'Correlation not Hermitian (check units/signs).');
assert(abs(mean(real(diag(Rfhphp))) - 1) < 1e-6, 'r_F(0) not 1.');
assert(abs(mean(real(diag(Rthphp))) - 1) < 1e-6, 'r_T(0) not 1.');

fprintf('\n=== Step 6: 2x1D LMMSE + NMSE ===\n');
[W_F, W_T] = build_W_filters(tau_hat, fd_hat, CF, CT, sigma2, cfg);
H_hat = lmmse_2x1d(Hp_ls, W_F, W_T);
nm = nmse_scalar(H_hat, H_true);
fprintf('NMSE=%.3e, NMSE(dB)=%.2f dB\n', nm, 10*log10(nm));

Hp_hat = H_hat(cfg.pilot_sc_idx, cfg.pilot_sym_idx);
corr = (Hp_hat(:)'*Hp_ls(:)) / (norm(Hp_hat(:))*norm(Hp_ls(:)) + 1e-12);
fprintf('Pilot-space normalized corr=%.3f\n', real(corr));
assert(real(corr) > 0.5, 'Estimated pilots mismatch LS pilots (axis/order issue).');

fprintf('\n=== Step 7: Update-check + reuse loop demo ===\n');
prev_sets = make_sets(tau_hat, fd_hat, CF, CT);
Wf = W_F; Wt = W_T;
updates = 0;
comp_sum = 0;
nmse_sum = 0;

ch_t = ch;
for t = 1:args.T_loop
    ch_t = drift_channel(ch_t, 2e-9, 50.0, 0.05);
    Ht_true = channel_cfr(ch_t, cfg);
    [Hp_ls_t,~,~,~] = pilot_ls(Ht_true, cfg, args.snr_db, args.seed + 100 + t);
    [tau_t, fd_t, ~] = sensing_2dfft(Hp_ls_t, cfg, args.Lhat, false);

    if args.use_ha
    [CF_t, CT_t, rho_t, ~] = ha_atu_module(tau_t, fd_t, tau_hat, fd_hat, args.kappa, cfg, args.ha_params);
    do_upd = need_update_ha(tau_t, fd_t, tau_hat, fd_hat, CF_t, CT_t, rho_t);
else
    do_upd = need_update(tau_t, fd_t, prev_sets);
end
    if do_upd
        if args.use_ha
        [Wf, Wt] = build_W_filters(tau_t, fd_t, CF_t, CT_t, sigma2, cfg);
        tau_hat = tau_t; fd_hat = fd_t; % refresh last-update reference
    else
        [Wf, Wt] = build_W_filters(tau_t, fd_t, CF, CT, sigma2, cfg);
    end
        if ~args.use_ha
        prev_sets = make_sets(tau_t, fd_t, CF, CT);
    end
        updates = updates + 1;
    end

    Ht_hat = lmmse_2x1d(Hp_ls_t, Wf, Wt);
    nmse_sum = nmse_sum + nmse_scalar(Ht_hat, Ht_true);
    comp_sum = comp_sum + complexity_proxy_paper(cfg, do_upd, 1.0);
end

fprintf('Loop intervals=%d, updates=%d, update_rate=%.3f\n', args.T_loop, updates, updates/args.T_loop);
fprintf('avg NMSE=%.3e, avg complexity proxy=%.3e\n', nmse_sum/args.T_loop, comp_sum/args.T_loop);

fprintf('\nAll Step 1-7 checkpoints PASSED.\n');
end
