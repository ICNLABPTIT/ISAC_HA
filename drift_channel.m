function ch2 = drift_channel(ch, tau_jitter_s, fd_jitter_hz, p_jump, seed)
%DRIFT_CHANNEL channel evolution for Step 7/8: slow drift + occasional jump.
if nargin >= 5
    rng(seed,'twister');
end
if nargin < 4
    p_jump = 0.05;
end

ch2 = ch;
ch2.tau_s = ch.tau_s + randn(size(ch.tau_s))*tau_jitter_s;
ch2.fd_hz = ch.fd_hz + randn(size(ch.fd_hz))*fd_jitter_hz;

if rand() < p_jump
    idx = randi(numel(ch2.tau_s));
    ch2.tau_s(idx) = ch2.tau_s(idx) + randn()*8*tau_jitter_s;
    ch2.fd_hz(idx) = ch2.fd_hz(idx) + randn()*8*fd_jitter_hz;
end

ch2.tau_s = min(max(ch2.tau_s, 0), 1e-6);
ch2.fd_hz = min(max(ch2.fd_hz, -20e3), 20e3);
end
