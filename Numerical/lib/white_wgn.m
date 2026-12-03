function wgn_signal = white_wgn(duration, fs, rms_val, n_channels)
% WHITE_WGN  Zero-mean, RMS-scaled white Gaussian noise.
%
%   wgn_signal = white_wgn(duration, fs, rms_val)
%   wgn_signal = white_wgn(duration, fs, rms_val, n_channels)
%
%   Generates n_channels independent white Gaussian noise (WGN) signals of
%   N = round(duration*fs) samples drawn from a standard normal
%   distribution; each channel is then made zero-mean and scaled to the
%   RMS value rms_val. Used by modal_simulate_data.m to add measurement
%   noise at a given signal-to-noise ratio.
%
%   INPUT
%   -----
%   duration   : positive scalar, signal duration in s
%   fs         : positive scalar, sampling frequency in Hz
%   rms_val    : positive scalar, target RMS value, in the unit of the
%                signal the noise is added to
%   n_channels : (optional) positive integer, number of independent
%                signals                                     (def: 1)
%
%   OUTPUT
%   ------
%   wgn_signal : real matrix [n_channels x N], zero-mean, RMS-scaled WGN,
%                unit of rms_val
%
%   DEPENDENCIES: Statistics and Machine Learning Toolbox (normrnd);
%                 Signal Processing Toolbox for rms in MATLAB releases
%                 where rms is not part of base MATLAB
%
%   LICENCE: GNU General Public License v3.0 (GPL 3.0) (see LICENSE)
%
%   AUTHOR(S): G. Dessena
%              Department of Aerospace Engineering, Universidad Carlos III de Madrid
%              gdessena@ing.uc3m.es
%
%   REFERENCES:
%     [1] G. Dessena, M. Civera, and A. Marcos, "Complex-valued data
%         partitioning for experimental modal analysis with the Loewner
%         Framework," arXiv:2612.02349, 2026. Preprint.
% =========================================================================

if nargin < 4 || isempty(n_channels), n_channels = 1; end

N = round(duration * fs);

% Generate raw Gaussian WGN for each channel
wgn_signal = normrnd(0,1,[n_channels, N]);

% Make each channel zero-mean and RMS-scaled
for ch = 1:n_channels
    wgn_signal(ch,:) = wgn_signal(ch,:) - mean(wgn_signal(ch,:));           % Zero mean
    wgn_signal(ch,:) = wgn_signal(ch,:) * rms_val / rms(wgn_signal(ch,:));  % Set RMS
end

end
