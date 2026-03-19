function H = channel_cfr(ch, cfg)
%CHANNEL_CFR CFR H(n,m) for n=0..N-1, m=0..M-1 (returned as N x M).
% Model:
%   H[n,m] = sum_l alpha_l * exp(-j2π nΔf τ_l) * exp(+j2π mT_o f_d,l)
%
% Note: MATLAB indices are 1-based. Here we use n0=(n-1), m0=(m-1).

n0 = (0:cfg.N-1).';     % N x 1
m0 = (0:cfg.M-1);       % 1 x M

H = complex(zeros(cfg.N, cfg.M));
for l = 1:numel(ch.tau_s)
    a = ch.gains(l);
    tau = ch.tau_s(l);
    fd = ch.fd_hz(l);
    H = H + a .* exp(-1i*2*pi*n0*cfg.delta_f_hz*tau) .* exp(1i*2*pi*m0*cfg.T_o_s*fd);
end
end
