function cfg = ofdm_config(varargin)
%OFDM_CONFIG  Step 1: Table-I configuration + derived quantities.
%
% cfg fields (core):
%   fc_hz, B_hz, delta_f_hz, T_o_s, N, M
%   delta_sc, delta_sym
%   NPer, MPer
%   S_slots
%
% derived:
%   pilot_sc_idx (1-based indices)
%   pilot_sym_idx (1-based indices)
%   Np, Mp
%   tau_bin, fd_bin
%   tau_resol, fd_resol
%
% Usage:
%   cfg = ofdm_config();
%   cfg = ofdm_config('S_slots',2);   % if you use S>1 sensing slots

cfg.fc_hz = 28e9;
cfg.B_hz = 200e6;
cfg.delta_f_hz = 120e3;
cfg.T_o_s = 8.9e-6;
cfg.N = 1584;
cfg.M = 56;

cfg.delta_sc = 8;
cfg.delta_sym = 8;

cfg.NPer = 1024;
cfg.MPer = 1024;

cfg.S_slots = 1;

% override by name-value
for k = 1:2:numel(varargin)
    cfg.(varargin{k}) = varargin{k+1};
end

% 1-based pilot index sets
cfg.pilot_sc_idx = 1:cfg.delta_sc:cfg.N;
cfg.pilot_sym_idx = 1:cfg.delta_sym:cfg.M;

cfg.Np = numel(cfg.pilot_sc_idx);
cfg.Mp = numel(cfg.pilot_sym_idx);

% bin widths (paper)
cfg.tau_bin = 1/(cfg.delta_f_hz * cfg.NPer * cfg.delta_sc);   % seconds
cfg.fd_bin  = 1/(cfg.T_o_s * cfg.MPer * cfg.delta_sym);       % Hz

% resolution widths (paper, with Hamming window factor 1.81)
cfg.tau_resol = 1.81/(cfg.N * cfg.delta_f_hz);                % seconds
cfg.fd_resol  = 1.81/(cfg.S_slots * cfg.M * cfg.T_o_s);       % Hz

end
