function [tau_hat, fd_hat, Per] = sensing_2dfft(Hp_ls, cfg, Lhat, do_plot)
%SENSING_2DFFT Step 4: tailored sensing via 2D FFT periodogram + peak picking.
% Inputs:
%   Hp_ls  : Np x Mp LS pilots
%   cfg    : config
%   Lhat   : number of peaks to extract
%   do_plot: true/false (optional) show RD map
% Outputs:
%   tau_hat: Lhat x 1 estimated delays (seconds)
%   fd_hat : Lhat x 1 estimated Dopplers (Hz)
%   Per    : NPer x MPer RD map (power)
%
% Transform (matching reference):
%   - window Hp_ls with 2D Hamming
%   - zero-pad to NPer x MPer
%   - IFFT along delay axis (rows) and FFT along Doppler axis (cols)
%   - fftshift along Doppler axis (cols)

if nargin < 4
    do_plot = false;
end

[Np, Mp] = size(Hp_ls);

aF = hamming(Np);
aT = hamming(Mp);
Hwin = (aF * aT.') .* Hp_ls;

A = complex(zeros(cfg.NPer, cfg.MPer));
A(1:Np, 1:Mp) = Hwin;

Fd = ifft(A, cfg.NPer, 1);
F  = fft(Fd, cfg.MPer, 2);
F  = fftshift(F, 2);

Per = abs(F).^2; % scaling not needed for peak indices

% guard sizes in bins (based on resolution)
guard_tau = max(1, round(cfg.tau_resol / cfg.tau_bin));
guard_fd  = max(1, round(cfg.fd_resol / cfg.fd_bin));

Pwork = Per;
tau_hat = zeros(Lhat,1);
fd_hat = zeros(Lhat,1);

for i = 1:Lhat
    [~, idx] = max(Pwork(:));
    [r, c] = ind2sub(size(Pwork), idx);

    % map indices to physical units (note 1-based -> bin 0 at r=1)
    tau_hat(i) = (r-1) * cfg.tau_bin;

    % doppler signed bin: after fftshift, center index = MPer/2+1
    c0 = c - (cfg.MPer/2 + 1);
    fd_hat(i) = c0 * cfg.fd_bin;

    r0 = max(1, r-guard_tau); r1 = min(cfg.NPer, r+guard_tau);
    c0s = max(1, c-guard_fd);  c1s = min(cfg.MPer, c+guard_fd);
    Pwork(r0:r1, c0s:c1s) = 0;
end

% sort by delay for stable pairing
[~, ord] = sort(tau_hat);
tau_hat = tau_hat(ord);
fd_hat = fd_hat(ord);

if do_plot
    imagesc(Per); axis xy; colorbar;
    title('RD map |FFT( IFFT(Hwin) )|^2');
    xlabel('Doppler bin (shifted)'); ylabel('Delay bin');
end

end
