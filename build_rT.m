function r = build_rT(k, fd_hat, CT, cfg)
%BUILD_RT Step 5: time correlation r_T(k)
% r_T(k) = (1/L) sum_l sinc(k*T_o*CT_l) * exp(+j2π k T_o fd_hat_l)

L = numel(fd_hat);
k = double(k);
r = complex(zeros(size(k)));
for l = 1:L
    r = r + sinc_norm(k*cfg.T_o_s*CT(l)) .* exp(1i*2*pi*k*cfg.T_o_s*fd_hat(l));
end
r = r / max(L,1);
end
