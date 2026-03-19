function [CF, CT, rho, dbg] = ha_atu_module(tau_hat, fd_hat, tau_prev, fd_prev, kappa, cfg, params)
%HA_ATU_MODULE Map sensing changes + compute budget to tolerances and update margin.
%
% This wraps ha_atu_paper() and produces physical tolerances:
%   CF_l = etaF_l * tau_base
%   CT_l = etaT_l * fd_base
% where tau_base/fd_base are chosen by params.base_mode ('resol' or 'bin').
%
% Normalized change scores:
%   phi_l = clip( |Δtau_l| / tau_ref , 0, 1 )
%   psi_l = clip( |Δfd_l| / fd_ref  , 0, 1 )
% where tau_ref/fd_ref are chosen by params.ref_mode ('resol' or 'bin').

if nargin < 7, params = struct(); end
if ~isfield(params,'alpha'), params.alpha = 0.5; end
if ~isfield(params,'theta'), params.theta = 0.5; end
if ~isfield(params,'eta_min'), params.eta_min = 0.5; end
if ~isfield(params,'eta_max'), params.eta_max = 4.0; end
if ~isfield(params,'rho_min'), params.rho_min = 0.0; end
if ~isfield(params,'rho_max'), params.rho_max = 0.5; end
if ~isfield(params,'normalize_centers'), params.normalize_centers = false; end
if ~isfield(params,'ref_mode'), params.ref_mode = 'bin'; end        % 'bin' or 'resol'
if ~isfield(params,'base_mode'), params.base_mode = 'resol'; end    % 'bin' or 'resol'

% pair paths by sorting delays (stable pairing)
[tau_s, ord_hat] = sort(tau_hat(:));
fd_s = fd_hat(:); fd_s = fd_s(ord_hat);

if isempty(tau_prev) || isempty(fd_prev)
    dtau = zeros(size(tau_s));
    dfd  = zeros(size(fd_s));
else
    [tau_p, ord_prev] = sort(tau_prev(:));
    fd_p = fd_prev(:); fd_p = fd_p(ord_prev);
    L = min(numel(tau_s), numel(tau_p));
    dtau = abs(tau_s(1:L) - tau_p(1:L));
    dfd  = abs(fd_s(1:L)  - fd_p(1:L));
    % pad if needed
    if numel(tau_s) > L
        dtau = [dtau; abs(tau_s(L+1:end) - tau_s(L))];
        dfd  = [dfd;  abs(fd_s(L+1:end)  - fd_s(L))];
    end
end

switch lower(params.ref_mode)
    case 'bin'
        tau_ref = cfg.tau_bin;
        fd_ref  = cfg.fd_bin;
    case 'resol'
        tau_ref = cfg.tau_resol;
        fd_ref  = cfg.fd_resol;
    otherwise
        error('ref_mode must be bin or resol');
end

phi = clip01(dtau / (tau_ref + 1e-18));
psi = clip01(dfd  / (fd_ref  + 1e-18));

[etaF, etaT, rho, uF, uT, c, terms] = ha_atu_paper(phi, psi, kappa, params.alpha, params.theta, ...
    params.eta_min, params.eta_max, params.rho_min, params.rho_max, params.normalize_centers);

switch lower(params.base_mode)
    case 'bin'
        tau_base = cfg.tau_bin;
        fd_base  = cfg.fd_bin;
    case 'resol'
        tau_base = cfg.tau_resol;
        fd_base  = cfg.fd_resol;
    otherwise
        error('base_mode must be bin or resol');
end

CF = etaF(:) * tau_base;
CT = etaT(:) * fd_base;

dbg.phi = phi; dbg.psi = psi; dbg.uF = uF; dbg.uT = uT; dbg.centers = c; dbg.terms = terms;
dbg.tau_sorted = tau_s; dbg.fd_sorted = fd_s; dbg.dtau = dtau; dbg.dfd = dfd;
dbg.tau_ref = tau_ref; dbg.fd_ref = fd_ref; dbg.tau_base = tau_base; dbg.fd_base = fd_base;

end
