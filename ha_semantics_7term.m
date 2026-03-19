function vals = ha_semantics_7term(alpha, beta, theta)
%HA_SEMANTICS_7TERM 7-term quantitative semantics (matches α=β=θ=0.5 template).
% Returns struct vals with fields:
%   very_low, low, little_low, medium, little_high, high, very_high

if nargin < 1, alpha = 0.5; end
if nargin < 2, beta  = 0.5; end %#ok<NASGU> (beta unused in this minimal numeric template)
if nargin < 3, theta = 0.5; end

a = alpha;
th = theta;

vals.very_low    = th * (1-a)^2;
vals.low         = th * (1-a);
vals.little_low  = th * (1-a + a^2);
vals.medium      = th;
vals.little_high = th + a*(1-th)*(1-a);
vals.high        = th + a*(1-th);
vals.very_high   = th + a*(1-th)*(2-a);

end
