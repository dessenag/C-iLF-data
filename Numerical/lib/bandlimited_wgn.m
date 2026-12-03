function wgn_signal = bandlimited_wgn(duration, fs, rms_val, n_channels, f_low, f_high, n_overlap)
% BANDLIMITED_WGN  Band-limited, zero-mean, RMS-scaled white Gaussian noise.
%
%   wgn_signal = bandlimited_wgn(duration, fs, rms_val)
%   wgn_signal = bandlimited_wgn(duration, fs, rms_val, n_channels)
%   wgn_signal = bandlimited_wgn(duration, fs, rms_val, n_channels, ...
%                                f_low, f_high)
%   wgn_signal = bandlimited_wgn(duration, fs, rms_val, n_channels, ...
%                                f_low, f_high, n_overlap)
%
%   Generates n_channels independent band-limited white Gaussian noise
%   signals of N = round(duration*fs) samples. For each channel, complex
%   Gaussian coefficients are drawn on the bins of a two-sided frequency
%   grid linspace(-fs/2, fs/2, N) with f_low <= |f| <= f_high (zero
%   elsewhere); the signal is the real part of the inverse FFT of the
%   ifftshift-ed spectrum. The mean is removed (when more than one bin is
%   selected) and the signal is scaled to the RMS value rms_val. If no bin
%   falls in the band, a warning is issued and zeros are returned. Used by
%   modal_build_system.m for the random excitation of the benchmark.
%
%   INPUT
%   -----
%   duration   : positive scalar, signal duration in s
%   fs         : positive scalar, sampling frequency in Hz
%   rms_val    : positive scalar, target RMS value, in the unit of the
%                signal to generate (N for the benchmark force)
%   n_channels : (optional) positive integer, number of independent
%                signals                                     (def: 1)
%   f_low      : (optional) scalar, lower band edge in Hz    (def: 0)
%   f_high     : (optional) scalar, upper band edge in Hz    (def: fs/2)
%   n_overlap  : (optional) scalar, accepted but not used by the
%                computation                                 (def: 16)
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
if nargin < 5 || isempty(f_low), f_low = 0; end
if nargin < 6 || isempty(f_high), f_high = fs/2; end
if nargin < 7 || isempty(n_overlap), n_overlap = 16; end

N = round(duration * fs);

% --- Frequency vector for full spectrum, centered at zero ---
f = linspace(-fs/2, fs/2, N);
mask = (abs(f) >= f_low) & (abs(f) <= f_high);

if sum(mask)==0
    warning('No frequency bins selected, returning zeros.');
    wgn_signal = zeros(n_channels, N);
    return
end

wgn_signal = zeros(n_channels, N);
for ch = 1:n_channels
    X = zeros(1, N);
    % Random phases for masked freqs
    X(mask) = (randn(1, sum(mask)) + 1i*randn(1, sum(mask)));
    % Enforce Hermitian symmetry for real signal
    X = ifftshift(X);
    x_time = real(ifft(X));
    % Remove mean if not DC-only
    if sum(mask) > 1
        x_time = x_time - mean(x_time);
    end
    % Scale to desired RMS
    current_rms = sqrt(mean(x_time.^2));
    if current_rms > 0
        x_time = x_time * rms_val / current_rms;
    end
    wgn_signal(ch,:) = x_time;
end
end
