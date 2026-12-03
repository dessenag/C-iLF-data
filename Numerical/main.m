% MAIN  Reproduce the numerical case study (Section 3) of the paper.
%
%   Data supporting: Complex-valued data partitioning for experimental
%   modal analysis with the Loewner Framework [1]. Numerical case study
%   (Section 3): six-degree-of-freedom benchmark.
%
%   Reproduces the numerical case study of [1] end to end: identification
%   of the 6-DoF benchmark by six methods (N4SID, DMD, pLSCF, RFP, standard
%   iLF, complex-valued iLF) over model orders 12:2:80, stabilisation
%   diagrams with pole selection on the noise-free data (Figures 3-8),
%   noise tracking at 60, 40, 25 and 10 dB SNR against the analytical modes
%   (Figures 9-20) and Tables 1-2. At the end the noise-free selection and
%   the noise maps are checked against the published values
%   (data/published_*.mat). The standard and complex-valued iLF are those
%   of the tutorial software [2], which get_cilf.m fetches from Zenodo.
%
%   USAGE
%   -----
%   Run main.m from this folder. Unless [2] is already on the MATLAB
%   path, get_cilf.m downloads its iLF.m and stabilisation_diagram.m
%   from Zenodo into C-iLF/ on the first run, which needs an internet
%   connection; no other configuration is needed. The settings in the
%   Settings section are:
%   DATA       'stored'   FRFs and IRFs used in the paper
%                         (data/benchmark_data.mat); the results then match
%                         the paper exactly.
%              'simulate' the data are simulated again: SEED = 'paper'
%                         regenerates the stored data exactly, an integer
%                         SEED gives a new realisation of the inputs and
%                         noise; needs the Control System, Signal Processing
%                         and Statistics and Machine Learning Toolboxes.
%   SEED       'paper' or an integer, used with DATA = 'simulate'.
%   SELECTION  'review'   (default) each noise-free stabilisation diagram
%                         opens with the poles selected in the paper already
%                         picked (green circles): press Done to accept them,
%                         or edit the selection first.
%              'manual'   the same, from an empty selection, as done for the
%                         paper: click one stable pole per mode, preferably
%                         at the highest stable order, then press Done.
%              'stored'   no window; the poles selected in the paper are
%                         picked programmatically (also used automatically
%                         when MATLAB runs without a display).
%   REFERENCE  'analytical' (paper) or 'own' (each method's noise-free
%                         selection) reference of the noise tracking; the
%                         check of the noise maps against the paper runs
%                         with 'analytical' only.
%   RUN_TIMING true runs the timing study of Table 2 (about 10 minutes).
%   NREPS      number of repetitions of the timing study (10).
%
%   OUTPUT
%   ------
%   Output/   identification_results.mat, stabilisation_results.mat,
%             noise_tracking_results.mat, timing_results.mat (with
%             RUN_TIMING = true)
%   Figures/  PDF of every figure of Section 3 (see README for the mapping
%             to the figure numbers of [1]); Figures/matlab/ holds PNG and
%             FIG
%   Output/StabilisationDiagrams/  the diagrams with the selected poles
%             (SELECTION = 'review' or 'manual')
%   C-iLF/    iLF.m, stabilisation_diagram.m, LICENSE and SOURCE.txt of
%             [2], written by get_cilf.m on the first run; delete the
%             folder to fetch the latest release again
%   Command Window: the source of C-iLF, Tables 1-2, the check against the
%             paper and the run time.
%
%   DEPENDENCIES: modal_simulate_data.m (DATA = 'simulate'),
%                 modal_identification.m, modal_stabilization.m,
%                 modal_noise_tracking.m, plot_stabilised_modeshapes_all.m,
%                 plot_stabilised_comparison_all.m, plot_loewner_magnitude.m,
%                 plot_noise_heatmaps.m, modal_timing.m, print_tables.m,
%                 check_against_paper.m, the lib/ routines they call, and
%                 get_cilf.m, which fetches iLF.m and
%                 stabilisation_diagram.m of [2] into C-iLF/;
%                 data files data/benchmark_data.mat,
%                 data/published_selection.mat and
%                 data/published_noise_tracking.mat.
%                 MATLAB R2021b or later (developed on R2025b).
%                 Internet access on the first run (get_cilf.m).
%                 DATA = 'stored' needs no toolbox; DATA = 'simulate' needs
%                 the Control System, Signal Processing and Statistics and
%                 Machine Learning Toolboxes.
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
%     [2] G. Dessena, "A tutorial for the complex-valued partitioning
%         version of the improved Loewner Framework for modal analysis,"
%         Software, Universidad Carlos III de Madrid, 2026,
%         doi: 10.5281/zenodo.24756623.
% =========================================================================

close all; clear; clc;

%% Settings
DATA       = 'stored';       % 'stored' | 'simulate'
SEED       = 'paper';        % DATA = 'simulate': 'paper' (exact data of the paper) or an integer (new realisation)
SELECTION  = 'review';       % 'review' | 'manual' | 'stored'
REFERENCE  = 'analytical';   % 'analytical' | 'own'
RUN_TIMING = false;          % Table 2 (about 10 minutes)
NREPS      = 10;             % repetitions of the timing study

%% 0. Paths
cfg.numDir = fileparts(mfilename('fullpath'));
if isempty(cfg.numDir) || ~isfile(fullfile(cfg.numDir, 'main.m')), cfg.numDir = pwd; end
cfg.dataDir = fullfile(cfg.numDir, 'data');
cfg.outDir  = fullfile(cfg.numDir, 'Output');
cfg.figDir  = fullfile(cfg.numDir, 'Figures');
cfg.auxDir  = fullfile(cfg.numDir, 'Figures', 'matlab');
cfg.resDir  = fullfile(cfg.outDir, 'StabilisationDiagrams');
addpath(cfg.numDir); addpath(fullfile(cfg.numDir, 'lib'));
get_cilf(cfg.numDir);
for d = {cfg.outDir, cfg.figDir, cfg.auxDir}
    if ~isfolder(d{1}), mkdir(d{1}); end
end
% High-order fits are close to singular by construction; their warnings
% carry no information here.
warning('off', 'MATLAB:nearlySingularMatrix');
warning('off', 'MATLAB:singularMatrix');
warning('off', 'MATLAB:rankDeficientMatrix');
tStart = tic;

%% 1. Data
switch lower(DATA)
    case 'stored'
        B = load(fullfile(cfg.dataDir, 'benchmark_data.mat'));
        data = B.data; meta = B.meta; baseline = B.baseline;
    case 'simulate'
        [data, meta, ~, baseline] = modal_simulate_data(SEED);
    otherwise
        error('DATA must be ''stored'' or ''simulate''.');
end
fprintf('Data: %s (%d excitations x %d noise conditions)\n', DATA, size(data, 1), size(data, 2));

%% 2. Identification sweep (six methods, orders 12:2:80, all 20 cases)
results = modal_identification(data, meta);
save(fullfile(cfg.outDir, 'identification_results.mat'), 'results', 'meta', '-v7.3');

%% 3. Stabilisation diagrams and pole selection (noise-free)
P = load(fullfile(cfg.dataDir, 'published_selection.mat'));
stabParams = P.stabParams;   % criteria of the paper (1 %, 5 %, MAC 0.98, ...)
stability = modal_stabilization(data, results, meta, stabParams, SELECTION, P, cfg.resDir);
save(fullfile(cfg.outDir, 'stabilisation_results.mat'), 'stability', 'baseline', 'meta', 'stabParams', '-v7.3');

%% 4. Noise tracking (60, 40, 25, 10 dB SNR)
[tracked, baselineUsed] = modal_noise_tracking(results, stability, baseline, meta, stabParams, REFERENCE);
signalNames  = meta.signalNames; snrLabels = meta.snrLabels;
noiseIdxList = find(~strcmp(snrLabels, 'NoNoise')); freqTolPct = 5;
save(fullfile(cfg.outDir, 'noise_tracking_results.mat'), 'tracked', 'baselineUsed', ...
    'signalNames', 'snrLabels', 'noiseIdxList', 'freqTolPct', 'REFERENCE', '-v7.3');

%% 5. Figures of Section 3
D = struct('outDir', cfg.outDir, 'figDir', cfg.figDir, 'auxDir', cfg.auxDir);
plot_stabilised_modeshapes_all(D);      % Figure 3
plot_stabilised_comparison_all(D);      % Figures 4, 6, 7, 8
plot_loewner_magnitude(D, data, meta);  % Figure 5
plot_noise_heatmaps(D);                 % Figures 9-20
close all;

%% 6. Timing study (Table 2)
timing = [];
if RUN_TIMING
    timing = modal_timing(data, meta, NREPS);
    save(fullfile(cfg.outDir, 'timing_results.mat'), 'timing', '-v7.3');
end
print_tables(baseline, timing, meta);

%% 7. Check against the paper
Q = load(fullfile(cfg.dataDir, 'published_noise_tracking.mat'));
if strcmpi(REFERENCE, 'analytical')
    check_against_paper(stability, tracked, P, Q, meta);
else
    check_against_paper(stability, [], P, Q, meta);
end
fprintf('\nmain.m finished in %.1f min.\n', toc(tStart) / 60);
