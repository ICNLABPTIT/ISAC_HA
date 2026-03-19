function [W_F, W_T, R_F_hphp, R_T_hphp] = build_W_filters(tau_hat, fd_hat, CF, CT, sigma2, cfg)
%BUILD_W_FILTERS Step 6: compute W_F (N x Np) and W_T (M x Mp).
% Uses right-division to avoid explicit inverses:
%   W_F = R_F_hhp / (R_F_hphp + sigma2 I)
%   W_T = R_T_hhp / (R_T_hphp + sigma2 I)

sc_p = cfg.pilot_sc_idx(:);   % Np x 1
sy_p = cfg.pilot_sym_idx(:);  % Mp x 1

n_all = (1:cfg.N).';
k_hhp = n_all - sc_p.';                 % (N x Np)
R_F_hhp = build_rF(k_hhp, tau_hat, CF, cfg);

k_hphp = sc_p - sc_p.';                 % (Np x Np)
R_F_hphp = build_rF(k_hphp, tau_hat, CF, cfg);

A = R_F_hphp + sigma2 * eye(cfg.Np);
W_F = R_F_hhp / A;

m_all = (1:cfg.M).';
k_thhp = m_all - sy_p.';                % (M x Mp)
R_T_hhp = build_rT(k_thhp, fd_hat, CT, cfg);

k_thphp = sy_p - sy_p.';                % (Mp x Mp)
R_T_hphp = build_rT(k_thphp, fd_hat, CT, cfg);

B = R_T_hphp + sigma2 * eye(cfg.Mp);
W_T = R_T_hhp / B;

end
