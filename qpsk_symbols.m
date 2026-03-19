function x = qpsk_symbols(n, seed)
%QPSK_SYMBOLS Unit-modulus QPSK symbols (n x 1).
% If seed provided, uses rng(seed,'twister') deterministically.

if nargin >= 2
    rng(seed,'twister');
end
b0 = randi([0 1], n, 1);
b1 = randi([0 1], n, 1);
sym = (2*b0-1) + 1i*(2*b1-1);
x = sym/sqrt(2);
end
