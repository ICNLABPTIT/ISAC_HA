function flag = need_update_ha(tau_hat, fd_hat, tau_prev, fd_prev, CF, CT, rho)
%NEED_UPDATE_HA Update rule in your LaTeX:
% UpdateFlag=1 if exists l such that:
%   Δtau_l > (1+rho)*CF_l/2  OR  Δfd_l > (1+rho)*CT_l/2
%
% Pair paths by sorting delays (consistent with ha_atu_module).

if isempty(tau_prev) || isempty(fd_prev)
    flag = true; return;
end

[tau_s, ord_hat] = sort(tau_hat(:));
fd_s = fd_hat(:); fd_s = fd_s(ord_hat);

[tau_p, ord_prev] = sort(tau_prev(:));
fd_p = fd_prev(:); fd_p = fd_p(ord_prev);

L = min(numel(tau_s), numel(tau_p));
dtau = abs(tau_s(1:L) - tau_p(1:L));
dfd  = abs(fd_s(1:L)  - fd_p(1:L));

CF = CF(:); CT = CT(:);
if numel(CF) ~= numel(tau_s)
    CF = CF(1) * ones(numel(tau_s),1);
end
if numel(CT) ~= numel(fd_s)
    CT = CT(1) * ones(numel(fd_s),1);
end

th_tau = (1+rho) * 0.5 * CF(1:L);
th_fd  = (1+rho) * 0.5 * CT(1:L);

flag = any(dtau > th_tau) || any(dfd > th_fd);
end
