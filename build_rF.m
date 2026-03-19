function r = build_rF(k, tau_hat, CF, cfg)
%BUILD_RF Step 5: frequency correlation r_F(k)
% r_F(k) = (1/L) sum_l sinc(k*Δf*CF_l) * exp(-j2π kΔf tau_hat_l)

L = numel(tau_hat);
k = double(k);
r = complex(zeros(size(k)));
for l = 1:L
    r = r + sinc_norm(k*cfg.delta_f_hz*CF(l)) .* exp(-1i*2*pi*k*cfg.delta_f_hz*tau_hat(l));
end
r = r / max(L,1);
end
