function [c, terms] = ha_centers_7term(alpha, theta, normalize01)
%HA_CENTERS_7TERM Return ordered centers c1..c7 from 7-term HA semantics.
% Semantics match Algorithm~1 in your LaTeX:
%   very_low    = θ(1-α)^2
%   low         = θ(1-α)
%   little_low  = θ(1-α+α^2)
%   medium      = θ
%   little_high = θ + α(1-θ)(1-α)
%   high        = θ + α(1-θ)
%   very_high   = θ + α(1-θ)(2-α)
%
% If normalize01=true, linearly maps centers to [0,1] using c1..c7.

if nargin < 1, alpha = 0.5; end
if nargin < 2, theta = 0.5; end
if nargin < 3, normalize01 = false; end

terms = {'very_low','low','little_low','medium','little_high','high','very_high'};
vals = ha_semantics_7term(alpha, 0.5, theta); %#ok<NASGU>
c = [vals.very_low; vals.low; vals.little_low; vals.medium; vals.little_high; vals.high; vals.very_high];

% ensure monotone
[~, ord] = sort(c, 'ascend');
c = c(ord);
terms = terms(ord);

if normalize01
    c = (c - c(1)) / (c(end) - c(1) + 1e-12);
end
end
