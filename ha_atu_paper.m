function [etaF, etaT, rho, uF, uT, c, terms] = ha_atu_paper(phi, psi, kappa, alpha, theta, eta_min, eta_max, rho_min, rho_max, normalize_centers)
%HA_ATU_PAPER Implements HA_ATU(·) exactly as your LaTeX Algorithm~1 (no FIS).
%
% Inputs:
%   phi, psi : Lx1 normalized change scores in [0,1]
%   kappa    : compute budget in [0,1]
%   alpha,theta: HA parameters (β omitted; not used in the 7-term semantics formula)
%   eta_min, eta_max : bounds for scaling factors
%   rho_min, rho_max : bounds for update margin rho
%   normalize_centers: if true, normalize c_i to [0,1] before mapping to eta (optional)
%
% Outputs:
%   etaF, etaT : Lx1 scaling factors for delay/Doppler tolerances
%   rho        : scalar update margin
%   uF, uT     : nearest-term indices (1..7)
%   c, terms   : centers and term names

if nargin < 4, alpha = 0.5; end
if nargin < 5, theta = 0.5; end
if nargin < 6, eta_min = 0.5; end
if nargin < 7, eta_max = 4.0; end
if nargin < 8, rho_min = 0.0; end
if nargin < 9, rho_max = 0.5; end
if nargin < 10, normalize_centers = false; end

[centers, terms] = ha_centers_7term(alpha, theta, normalize_centers);
c = centers(:);

phi = phi(:); psi = psi(:);
L = numel(phi);

rF = clip01(0.5*phi + 0.5*(1-kappa));
rT = clip01(0.5*psi + 0.5*(1-kappa));

uF = zeros(L,1); uT = zeros(L,1);
etaF = zeros(L,1); etaT = zeros(L,1);

for l = 1:L
    [~, uF(l)] = min(abs(rF(l) - c));
    [~, uT(l)] = min(abs(rT(l) - c));
    etaF(l) = eta_min + (eta_max - eta_min) * c(uF(l));
    etaT(l) = eta_min + (eta_max - eta_min) * c(uT(l));
end

rho = rho_min + (rho_max - rho_min) * (1 - kappa);

end
