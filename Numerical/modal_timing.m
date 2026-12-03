function timing = modal_timing(data, meta, nReps)
% MODAL_TIMING  Timing study of the six identification methods (Table 2).
%
%   timing = modal_timing(data, meta)
%   timing = modal_timing(data, meta, nReps)
%
%   Timing study of Table 2 of [1]: wall-clock time (tic/toc) of the
%   complete 35-order sweep (meta.orders) of each method, repeated nReps
%   times on the noise-free data of each excitation. The calls are those of
%   modal_identification.m. Called by main.m (step 6) when RUN_TIMING is
%   true; the medians are printed by print_tables.m. Results depend on the
%   machine; the paper used MATLAB R2025b in batch mode on Windows 11
%   (2 x Intel Xeon E5-2673 v4).
%
%   INPUT
%   -----
%   data  : struct array [nSignals x nSNR] (4 x 5), as in
%           data/benchmark_data.mat; the noise-free column ('NoNoise') is
%           used: .FRF (complex [6 x 1 x Nf], accelerance), .freq
%           (vector [Nf], Hz), .irf ([6 x nIRF] impulse response) and .dt
%           (sampling interval, s)
%   meta  : structure, fields .orders (model orders, 12:2:80), .snrLabels
%           and .signalNames (cell arrays of char), .fs (sampling
%           frequency, Hz), .N4SID_NBLOCK (block rows of n4sid_fr) and
%           .ILF_SEED (seed of the iLF tangential directions)
%   nReps : (optional) positive integer, repetitions per method
%                                                        (def: 10, as in [1])
%
%   OUTPUT
%   ------
%   timing : struct array [1 x nSignals], fields N4SID, DMD, pLSCF, RFP,
%            iLF_Standard and iLF_Complex, each a [1 x nReps] vector of
%            wall-clock times in s. Progress is printed to the Command
%            Window; no file is written (main.m saves timing_results.mat).
%
%   DEPENDENCIES: lib/n4sid_fr.m, lib/DMD_id.m, hankel_embed.m,
%                 lib/pLSCF_id.m, lib/RFP_id.m, C-iLF/iLF.m (fetched by
%                 get_cilf.m); no toolbox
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

if nargin < 3 || isempty(nReps), nReps = 10; end
orders = meta.orders;
q = find(strcmp(meta.snrLabels, 'NoNoise'), 1);
fields = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'iLF_Standard', 'iLF_Complex'};
timing = struct();
for s = 1:size(data, 1)
    FRF = data(s, q).FRF; freq = data(s, q).freq; irf = data(s, q).irf; dt = data(s, q).dt;
    n = size(FRF, 1);
    dEmbed = ceil(max(orders) / (2 * n)) + 2;
    optR = struct('order', orders, 'partition', 'real',    'seed', meta.ILF_SEED);
    optC = struct('order', orders, 'partition', 'complex', 'seed', meta.ILF_SEED);
    t = zeros(numel(fields), nReps);
    for r = 1:nReps
        tic; n4sid_fr(FRF, freq, orders, 'fs', meta.fs, 'NBlock', meta.N4SID_NBLOCK, 'Fit', 'none'); t(1, r) = toc;
        tic; DMD_id(hankel_embed(irf, dEmbed), dt, orders); t(2, r) = toc;
        tic; pLSCF_id(FRF, freq, orders); t(3, r) = toc;
        tic; RFP_id(FRF, freq, orders); t(4, r) = toc;
        tic; iLF(FRF, freq, optR); t(5, r) = toc;
        tic; iLF(FRF, freq, optC); t(6, r) = toc;
    end
    for m = 1:numel(fields)
        timing(s).(fields{m}) = t(m, :);
    end
    fprintf('Timing study complete: signal=%s (%d repetitions per method)\n', meta.signalNames{s}, nReps);
end
end
