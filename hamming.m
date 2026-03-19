function w = hamming(N)
%HAMMING Minimal dependency Hamming window (column vector), shadows toolbox if absent.
%   w = hamming(N) returns an N-point symmetric Hamming window:
%       w(n) = 0.54 - 0.46*cos(2*pi*n/(N-1)), n=0..N-1
%
% This file is included to make the repo runnable without Signal Processing Toolbox.

if nargin < 1
    error('hamming:MissingInput','N is required');
end
if N <= 0 || floor(N) ~= N
    error('hamming:InvalidN','N must be a positive integer');
end
if N == 1
    w = 1;
    return;
end
n = (0:N-1).';
w = 0.54 - 0.46*cos(2*pi*n/(N-1));
end
