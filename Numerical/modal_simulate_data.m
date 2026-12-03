function [data, meta, system, baseline] = modal_simulate_data(seed)
% MODAL_SIMULATE_DATA  Simulate a new realisation of the 6-DoF benchmark.
%
%   [data, meta, system, baseline] = modal_simulate_data()
%   [data, meta, system, baseline] = modal_simulate_data(seed)
%
%   Simulates a new realisation of the data of the numerical case study
%   (Section 3 of [1]): the four excitations (impulse, random, swept sine,
%   pink noise) applied to the 6-DoF benchmark of modal_build_system.m,
%   white Gaussian noise added to the input and to each output at 60, 40,
%   25 and 10 dB SNR, and the FRF/IRF processing of the paper. The output
%   has the same layout as data/benchmark_data.mat, which holds the
%   realisation used in the paper. Called by main.m when DATA = 'simulate'
%   (with DATA = 'stored', main.m loads data/benchmark_data.mat instead).
%
%   FRF: impulse and swept sine use the full-record spectral ratio (no
%   window, no averaging); random and pink noise use the H1 estimator
%   (Hann window, 4096-sample segments, 50 % overlap). The frequency-domain
%   methods receive the 1-100 Hz band, decimated by keeping one line in
%   decim = max(1, floor(Nband/500)), where Nband is the number of lines in
%   the band. DMD, the time-domain method, receives the IRF obtained by
%   inverse FFT of the full one-sided FRF (first nIRFmax = 4096 samples).
%
%   INPUT
%   -----
%   seed : (optional) integer or 'paper'                       (def: [])
%          integer: seeds the random inputs and the added noise
%          (rng 'twister'), giving an independent realisation;
%          'paper': reproduces the random-number sequence of the original
%          run, and therefore the stored data of the paper exactly: inputs
%          generated from seed 1, and the generator reset to the iLF seed
%          (42) and advanced by the tangential directions after every
%          case, as the original pipeline did when it re-seeded each iLF
%          call;
%          []: the generator is not seeded.
%
%   OUTPUT
%   ------
%   data     : struct array [4 x 5] (excitation x noise condition), fields:
%       .FRF  - complex [6 x 1 x Nf], accelerance FRF in the 1-100 Hz
%               band, (m/s^2)/N
%       .freq - real vector [Nf], frequency lines in Hz
%       .irf  - real [6 x nIRF], impulse response from the full FRF,
%               (m/s^2)/(N s), nIRF <= 4096
%       .tIRF - real vector [nIRF], time axis of .irf in s
%       .dt   - scalar, sampling interval in s (1/512)
%   meta     : structure, fields .signalNames (cell [1 x 4]), .snrLabels
%              (cell [1 x 5]), .snrValues ([1 x 5] SNR in dB, Inf = no
%              noise), .fs (Hz), .T (s), .N (samples), .F_ref (N),
%              .orders (model orders 12:2:80), .ILF_SEED (42), .nIRFmax,
%              .N4SID_NBLOCK and .description (char)
%   system   : structure, fields .M (kg), .C (N s/m), .K (N/m), each
%              [6 x 6], and the Rayleigh coefficients .alphaR (1/s) and
%              .betaR (s)
%   baseline : structure, fields .fn_true ([6 x 1] natural frequencies,
%              Hz), .zeta_true ([6 x 1] damping ratios, -) and
%              .Phi_norm_true ([6 x 6] unit-max normalised mode shapes)
%   Progress is printed to the Command Window; no file is written.
%
%   DEPENDENCIES: modal_build_system.m (which calls lib/bandlimited_wgn.m,
%                 lib/pink_noise.m and lib/MDOF_simulation_lsim.m),
%                 lib/white_wgn.m, lib/positiveFFT.m, lib/h1_frf.m,
%                 frf_to_irf.m; Control System Toolbox (lsim), Signal
%                 Processing Toolbox (chirp, h1_frf) and Statistics and
%                 Machine Learning Toolbox (white_wgn)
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

if nargin < 1, seed = []; end
paperSequence = ischar(seed) || isstring(seed);
if paperSequence
    assert(strcmpi(seed, 'paper'), 'seed must be an integer or ''paper''.');
    S = modal_build_system(1);
else
    S = modal_build_system(seed);
end

data = struct('FRF', {}, 'freq', {}, 'irf', {}, 'tIRF', {}, 'dt', {});
for s = 1:numel(S.signalNames)
    for q = 1:numel(S.snrLabels)
        n = S.n; fs = S.fs; T = S.T; dt = S.dt;
        xN = S.x_raw{s};
        aN = S.a_raw{s};

        % Additive white Gaussian noise on the input and on each output
        if isfinite(S.snrValues(q))
            xN = xN + white_wgn(T, fs, sqrt(mean(xN.^2) / 10^(S.snrValues(q) / 10)), 1);
            for ch = 1:n
                aN(ch, :) = aN(ch, :) + white_wgn(T, fs, ...
                    sqrt(mean(aN(ch, :).^2) / 10^(S.snrValues(q) / 10)), 1);
            end
        end

        % Full one-sided FRF, DC to just below Nyquist
        if s == 1 || s == 3   % Impulse, Sine: raw FFT ratio, no windowing
            [Xf, freqFull] = positiveFFT(xN, fs);
            FRF_full = zeros(n, 1, numel(freqFull));
            Xf_safe = Xf;
            Xf_safe(abs(Xf_safe) < eps) = eps;
            for ch = 1:n
                [Yf, ~] = positiveFFT(aN(ch, :), fs);
                FRF_full(ch, 1, :) = Yf ./ Xf_safe;
            end
        else                  % Random, Pink: H1 estimator
            [FRF_full, freqFull] = h1_frf(xN, aN, fs, 'hann', 4096, 2048, 'vectorised');
            FRF_full = FRF_full(:, :, 1:end - 1);   % drop the Nyquist bin
            freqFull = freqFull(1:end - 1);
        end

        % 1-100 Hz band, decimated by keeping one line in floor(Nband/500)
        band = freqFull >= 1 & freqFull <= 100;
        idxBand = find(band);
        decim = max(1, floor(numel(idxBand) / 500));
        idxKeep = idxBand(1:decim:end);

        % IRF from the full FRF, for the time-domain methods
        [irfFull, tIRFfull] = frf_to_irf(FRF_full, fs);
        nIRF = min(size(irfFull, 2), S.nIRFmax);

        data(s, q).FRF  = FRF_full(:, :, idxKeep);
        data(s, q).freq = freqFull(idxKeep);
        data(s, q).irf  = irfFull(:, 1:nIRF);
        data(s, q).tIRF = tIRFfull(1:nIRF);
        data(s, q).dt   = dt;
        fprintf('Simulated: signal=%s, noise=%s\n', S.signalNames{s}, S.snrLabels{q});

        % Original sequence: each case ended with the iLF calls, preceded by
        % rng(ILF_SEED) and drawing the tangential directions L and R
        if paperSequence
            nLines = numel(idxKeep);
            rng(S.ILF_SEED, 'twister');
            randn(ceil(nLines / 2), n);     % left directions
            randn(1, floor(nLines / 2));    % right directions
        end
    end
end

meta = struct('signalNames', {S.signalNames}, 'snrLabels', {S.snrLabels}, ...
    'snrValues', S.snrValues, 'fs', S.fs, 'T', S.T, 'N', S.N, 'F_ref', S.F_ref, ...
    'orders', S.orders, 'ILF_SEED', S.ILF_SEED, 'nIRFmax', S.nIRFmax, ...
    'N4SID_NBLOCK', S.N4SID_NBLOCK, 'description', sprintf('Simulated realisation, seed %s', mat2str(seed)));
system   = struct('M', S.M, 'C', S.C, 'K', S.K, 'alphaR', S.alphaR, 'betaR', S.betaR);
baseline = struct('fn_true', S.fn_true, 'zeta_true', S.zeta_true, 'Phi_norm_true', S.Phi_norm_true);
end
