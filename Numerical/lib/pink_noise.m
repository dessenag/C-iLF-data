function wgn_signal = pink_noise(duration, fs, rms_val, n_channels)
% PINK_NOISE  Zero-mean, RMS-scaled pink (1/f) noise.
%
%   wgn_signal = pink_noise(duration, fs, rms_val)
%   wgn_signal = pink_noise(duration, fs, rms_val, n_channels)
%
%   Generates n_channels independent pink noise signals of
%   N = round(duration*fs) samples. Pink noise has a power spectral
%   density S(f) ~ 1/f, i.e. an amplitude spectrum ~ 1/sqrt(f). For each
%   channel, complex Gaussian coefficients on the two-sided frequency grid
%   linspace(-fs/2, fs/2, N) are shaped by 1/sqrt(|f|) (zero at f = 0),
%   and the signal is the real part of the inverse FFT of the
%   ifftshift-ed spectrum, with the same construction as
%   bandlimited_wgn.m. The mean is removed and the signal is scaled to the
%   RMS value rms_val. Used by modal_build_system.m for the pink-noise
%   excitation of the benchmark.
%
%   INPUT
%   -----
%   duration   : positive scalar, signal duration in s
%   fs         : positive scalar, sampling frequency in Hz
%   rms_val    : positive scalar, target RMS value, in the unit of the
%                signal to generate (N for the benchmark force)
%   n_channels : (optional) positive integer, number of independent
%                signals                                     (def: 1)
%
%   OUTPUT
%   ------
%   wgn_signal : real matrix [n_channels x N], noise signals, unit of
%                rms_val
%
%   DEPENDENCIES: none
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

% --- Frequency vector for full spectrum, centered at zero ---
f = linspace(-fs/2, fs/2, N);
mag = zeros(1, N);
nz = f ~= 0;
mag(nz) = 1 ./ sqrt(abs(f(nz)));   % 1/sqrt(f) amplitude shaping, DC = 0

wgn_signal = zeros(n_channels, N);
for ch = 1:n_channels
    X = mag .* (randn(1, N) + 1i*randn(1, N));
    % Enforce Hermitian symmetry for real signal
    X = ifftshift(X);
    x_time = real(ifft(X));
    % Remove mean (DC already zeroed, but guard numerical residue)
    x_time = x_time - mean(x_time);
    % Scale to desired RMS
    current_rms = sqrt(mean(x_time.^2));
    if current_rms > 0
        x_time = x_time * rms_val / current_rms;
    end
    wgn_signal(ch, :) = x_time;
end
end
