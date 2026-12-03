function [X, freq] = positiveFFT(x, Fs, n)
% POSITIVEFFT  Single-sided FFT of a signal.
%
%   [X, freq] = positiveFFT(x, Fs)
%   [X, freq] = positiveFFT(x, Fs, n)
%
%   Computes the FFT of x over N = 2*n points (zero-padded or truncated),
%   normalised by N, and keeps the positive-frequency half, the first
%   ceil(N/2) = n lines. A row vector is turned into a column; a matrix
%   is transformed column by column, one channel per column. Used by
%   modal_simulate_data.m for the FFT-ratio FRFs of the impulse and sine
%   sweep excitations.
%
%   INPUT
%   -----
%   x    : real or complex vector [N_x x 1] or [1 x N_x], or matrix
%          [N_x x nCh] with one channel per column, signal in any unit
%   Fs   : positive scalar, sampling frequency in Hz
%   n    : (optional) positive integer, half the FFT length
%                                         (def: floor(length(x)/2))
%
%   OUTPUT
%   ------
%   X    : complex matrix [n x nCh] ([n x 1] for a vector), single-sided
%          FFT divided by N, unit of x
%   freq : real row vector [1 x n], frequency lines in Hz, from 0 in
%          steps of Fs/N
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

    % Set default value for n if not provided
    if nargin < 3
        n = floor(length(x) / 2);
    end

    % Orient a single-channel row vector as a column so the row-indexed
    % single-sided truncation below works regardless of caller orientation.
    % N x nCh multi-channel matrices are left untouched.
    if isvector(x) && size(x, 1) == 1
        x = x(:);
    end

    N = n * 2;             % Total number of points in FFT
    k = 0:N-1;             % FFT index vector
    T = N / Fs;            % Total duration corresponding to N points
    freq = k / T;          % Frequency vector

    X = fft(x, N) / N;     % Compute and normalise the FFT
    cutOff = ceil(N / 2);  % Keep only the positive frequencies
    X = X(1:cutOff, :);    % Single-sided FFT result
    freq = freq(1:cutOff); % Corresponding frequency values
end
