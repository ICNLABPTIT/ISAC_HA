function ch = make_case_study_channel(seed)
%MAKE_CASE_STUDY_CHANNEL Step 2: 3-path sparse channel (paper case study).
% Returns struct ch with fields:
%   tau_s  (Lx1) seconds
%   fd_hz  (Lx1) Hz
%   gains  (Lx1) complex
%
% Case study:
%   rel powers [0,-5,-8] dB
%   tau [100,200,400] ns
%   fd [0,-1.87,3.73] kHz

if nargin>=1
    rng(seed,'twister');
end

ch.tau_s = [100e-9; 200e-9; 400e-9];
ch.fd_hz = [0.0; -1.87e3; 3.73e3];

pow_db = [0; -5; -8];
pow_lin = 10.^(pow_db/10);

ph = 2*pi*rand(3,1);
ch.gains = sqrt(pow_lin) .* exp(1i*ph);

% normalize average |gain|^2 to ~1
ch.gains = ch.gains / sqrt(mean(abs(ch.gains).^2));

end
