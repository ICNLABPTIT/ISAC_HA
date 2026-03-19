function ok = check_tableI_params()
%CHECK_TABLEI_PARAMS Print and validate Table-I parameters against ofdm_config().
% Returns ok=true if core values match the paper's Table I.

cfg = ofdm_config();

paper.fc_hz = 28e9;
paper.B_hz = 200e6;
paper.delta_f_hz = 120e3;
paper.T_o_s = 8.9e-6;
paper.N = 1584;
paper.M = 56;

fprintf('=== Table I check ===\n');
fprintf('fc_hz:      cfg=%g, paper=%g\n', cfg.fc_hz, paper.fc_hz);
fprintf('B_hz:       cfg=%g, paper=%g\n', cfg.B_hz, paper.B_hz);
fprintf('delta_f_hz: cfg=%g, paper=%g\n', cfg.delta_f_hz, paper.delta_f_hz);
fprintf('T_o_s:      cfg=%g, paper=%g\n', cfg.T_o_s, paper.T_o_s);
fprintf('N:          cfg=%d, paper=%d\n', cfg.N, paper.N);
fprintf('M:          cfg=%d, paper=%d\n', cfg.M, paper.M);

ok = (cfg.fc_hz==paper.fc_hz) && (cfg.B_hz==paper.B_hz) && (cfg.delta_f_hz==paper.delta_f_hz) && ...
     (cfg.T_o_s==paper.T_o_s) && (cfg.N==paper.N) && (cfg.M==paper.M);

fprintf('Derived pilot counts: Np=%d, Mp=%d (delta_sc=%d, delta_sym=%d)\n', cfg.Np, cfg.Mp, cfg.delta_sc, cfg.delta_sym);
fprintf('Derived bin widths: tau_bin=%.3f ns, fd_bin=%.3f Hz\n', cfg.tau_bin*1e9, cfg.fd_bin);
fprintf('Derived resol widths: tau_resol=%.3f ns, fd_resol=%.3f Hz\n', cfg.tau_resol*1e9, cfg.fd_resol);

% Note: B_hz may differ from N*delta_f_hz if guard bands/edge allocation exist.
B_eff = cfg.N * cfg.delta_f_hz;
fprintf('Effective OFDM bandwidth N*delta_f = %.3f MHz (Table B=%.3f MHz)\n', B_eff/1e6, cfg.B_hz/1e6);

if ok
    fprintf('PASS: cfg matches Table I.\n');
else
    fprintf('FAIL: cfg does not match Table I. Please edit ofdm_config.m.\n');
end
end
