function [Hp_ls, Yp, Xp, Hp_true] = pilot_ls(H_true, cfg, snr_db, seed)
%PILOT_LS Step 3: DMRS pilots + LS on pilots.
% Inputs:
%   H_true : N x M CFR
%   cfg    : config struct
%   snr_db : SNR in dB
%   seed   : rng seed (optional)
% Outputs:
%   Hp_ls  : Np x Mp LS estimate at pilots
%   Yp     : Np x Mp received pilots
%   Xp     : Np x Mp transmitted pilots
%   Hp_true: Np x Mp true CFR at pilots

if nargin >= 4
    rng(seed,'twister');
end

Np = cfg.Np; Mp = cfg.Mp;
sc = cfg.pilot_sc_idx;
sy = cfg.pilot_sym_idx;

Xp = reshape(qpsk_symbols(Np*Mp), Np, Mp);

Hp_true = H_true(sc, sy);

sigma2 = 10^(-snr_db/10);
W = sqrt(sigma2/2) .* (randn(Np,Mp) + 1i*randn(Np,Mp));

Yp = Hp_true .* Xp + W;
Hp_ls = Yp ./ Xp;

end
