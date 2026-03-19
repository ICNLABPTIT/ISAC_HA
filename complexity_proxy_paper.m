function c = complexity_proxy_paper(cfg, did_update, k_inv)
%COMPLEXITY_PROXY_PAPER Step 8: paper-style complexity proxy.
% Reuse: O(NPer*MPer*log(.) + N*Np*Mp + N*M*Mp)
% Update: add coefficient computation cost for two 1D filters.

if nargin < 3
    k_inv = 1.0;
end

sensing = cfg.NPer * cfg.MPer * log2(cfg.NPer * cfg.MPer);
apply_cost = cfg.N * cfg.Np * cfg.Mp + cfg.N * cfg.M * cfg.Mp;

if ~did_update
    c = sensing + apply_cost;
    return;
end

Np = cfg.Np; Mp = cfg.Mp; N = cfg.N; M = cfg.M;
coeff_cost = Mp*(k_inv*(Np^3) + N*(Np^2) + N*Np) + N*(k_inv*(Mp^3) + M*(Mp^2) + M*Mp);
c = sensing + apply_cost + coeff_cost;

end
