function [irf, tIRF] = frf_to_irf(FRF, fs)
% FRF_TO_IRF  Impulse response from a one-sided FRF by two-sided inverse FFT.
%
%   [irf, tIRF] = frf_to_irf(FRF, fs)
%
%   Converts a one-sided FRF (DC to just below the Nyquist frequency,
%   uniformly spaced) into a real-valued impulse response through a
%   two-sided IFFT with Hermitian symmetry. Called by modal_simulate_data.m,
%   which keeps the first nIRFmax samples as data(s, q).irf: this gives the
%   time-domain identification a starting point derived from the FRF
%   instead of the raw simulated time signals (numerical case study,
%   Section 3 of [1]). In modal_identification.m the IRF is the input of
%   DMD; N4SID receives the FRF directly.
%
%   The Nyquist bin itself must be real-valued (Hermitian symmetry) but is
%   not measured (the one-sided data stop just below it). Using the real
%   part of the last measured bin instead of forcing it to zero preserves
%   continuity with its neighbour, since the benchmark FRF has no resonance
%   anywhere near fs/2 = 256 Hz (all 6 physical modes are below 100 Hz).
%
%   INPUT
%   -----
%   FRF : complex array [P x 1 x Nf], one-sided FRF of P outputs and one
%         input on Nf uniformly spaced lines from 0 Hz to just below fs/2
%         (in the benchmark, accelerance in (m/s^2)/N, P = 6)
%   fs  : positive scalar, sampling frequency (Hz)
%
%   OUTPUT
%   ------
%   irf  : real matrix [P x 2*Nf], impulse response, one row per output
%          (FRF unit multiplied by Hz)
%   tIRF : real row vector [1 x 2*Nf], time axis (s), from 0 in steps
%          of 1/fs
%
%   DEPENDENCIES: none
%
%   LICENCE: Creative Commons Attribution 4.0 International (CC BY 4.0) (see LICENSE at the repository root)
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

P = size(FRF, 1);
Hmat = reshape(FRF, P, []);       % P x Nf
Nf = size(Hmat, 2);
N_fft = 2 * Nf;

Hfull = zeros(P, N_fft);
Hfull(:, 1:Nf) = Hmat;                          % DC ... just-below-Nyquist
Hfull(:, Nf + 1) = real(Hmat(:, end));           % Nyquist bin (real, continuous)
Hfull(:, Nf + 2:end) = conj(Hmat(:, end:-1:2)); % mirror (excludes DC)

irf = real(ifft(Hfull, [], 2)) * fs;
tIRF = (0:N_fft - 1) / fs;
end
