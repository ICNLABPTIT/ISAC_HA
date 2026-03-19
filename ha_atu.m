function [CF, CT, term, g] = ha_atu(tau_hat, fd_hat, tau_prev, fd_prev, cfg, alpha, beta, theta, drift_bins)
%HA_ATU Replaceable HA-based tolerance update (non-FIS).
% Outputs:
%   CF, CT : per-path tolerances (seconds, Hz)
%   term   : chosen linguistic term
%   g      : quantitative semantics value in [0.125..0.875] (for α=β=θ=0.5)
%
% Minimal, testable design:
%   - compute drift in RD-map bins: max(|Δtau|/tau_bin, |Δfd|/fd_bin)
%   - map drift score to 7 linguistic terms
%   - scale paper's (tau_resol, fd_resol) by scale = 2*g (so g=0.5 -> baseline)

if nargin < 6, alpha = 0.5; end
if nargin < 7, beta  = 0.5; end %#ok<NASGU>
if nargin < 8, theta = 0.5; end
if nargin < 9 || isempty(drift_bins)
    drift_bins = [0.5 1.0 2.0 4.0 6.0 8.0];
end

vals = ha_semantics_7term(alpha, beta, theta);

if isempty(tau_prev) || isempty(fd_prev)
    term = 'medium';
    g = vals.(term);
else
    tau_hat_s = sort(tau_hat(:));
    tau_prev_s = sort(tau_prev(:));

    [~, ord_hat] = sort(tau_hat(:));
    [~, ord_prev] = sort(tau_prev(:));
    fd_hat_s = fd_hat(ord_hat);
    fd_prev_s = fd_prev(ord_prev);

    L = min(numel(tau_hat_s), numel(tau_prev_s));
    if L == 0
        score = inf;
    else
        dtau = abs(tau_hat_s(1:L) - tau_prev_s(1:L));
        dfd  = abs(fd_hat_s(1:L)  - fd_prev_s(1:L));
        score_tau = max(dtau)/cfg.tau_bin;
        score_fd  = max(dfd)/cfg.fd_bin;
        score = max(score_tau, score_fd);
    end

    b = drift_bins;
    if score <= b(1)
        term = 'very_low';
    elseif score <= b(2)
        term = 'low';
    elseif score <= b(3)
        term = 'little_low';
    elseif score <= b(4)
        term = 'medium';
    elseif score <= b(5)
        term = 'little_high';
    elseif score <= b(6)
        term = 'high';
    else
        term = 'very_high';
    end
    g = vals.(term);
end

scale = 2*g;
CF = scale * cfg.tau_resol * ones(size(tau_hat(:)));
CT = scale * cfg.fd_resol  * ones(size(fd_hat(:)));

end
