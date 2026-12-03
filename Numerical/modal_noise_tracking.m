function [tracked, baselineUsed] = modal_noise_tracking(results, stability, baseline, meta, stabParams, reference)
% MODAL_NOISE_TRACKING  Track the reference modes through the noisy conditions.
%
%   [tracked, baselineUsed] = modal_noise_tracking(results, stability, baseline, meta, stabParams)
%   [tracked, baselineUsed] = modal_noise_tracking(results, stability, baseline, meta, stabParams, reference)
%
%   Noise study of the paper (Section 3.3 of [1]), called by main.m
%   (Section 4); its output gives the noise maps of Figures 9-20 of [1].
%   For every excitation, method and noisy condition (60, 40, 25, 10 dB
%   SNR), the identification sweep is passed through the same stability
%   filter as the noise-free diagrams (stabilisation_diagram.m, no plot, no
%   clicking) and each reference mode is searched from the highest model
%   order downward. A mode is recovered by the first stable pole within
%   freqTolPct = 5 % of the reference natural frequency and with
%   MAC >= macMinTrack = 0.8 against the reference mode shape
%   (track_modes_vs_baseline.m); otherwise it is not recovered (NaN).
%   Progress is printed to the Command Window.
%
%   INPUT
%   -----
%   results    : struct array [4 x 5] (excitation x noise condition),
%                output of modal_identification.m; results(s, q).<method>
%                is a struct array over orders with .order and .ident =
%                [f_n (Hz); zeta (-); mode shape (6 rows)]
%   stability  : struct array, one element per excitation (4), output of
%                modal_stabilization.m; stability(s).<method>.selectedModes
%                (.id [8 x nSel], .order) is the reference when
%                reference = 'own'
%   baseline   : structure, analytical modes, fields:
%       .fn_true       - real vector [6 x 1], natural frequencies (Hz)
%       .zeta_true     - real vector [6 x 1], damping ratios (-)
%       .Phi_norm_true - real matrix [6 x 6], mode shapes (columns)
%   meta       : structure, fields:
%       .signalNames - cell [1 x 4], excitation names
%       .snrLabels   - cell [1 x 5], noise conditions ('NoNoise' is skipped)
%   stabParams : structure, stability criteria passed to
%                stabilisation_diagram.m (in main.m, those of the paper,
%                from data/published_selection.mat)
%   reference  : (optional) char, reference modes of the tracking
%                                                      (def: 'analytical')
%       'analytical' (paper) - the six analytical modes; the maps then
%                              report the total error at each SNR,
%                              noise-free error included.
%       'own'                - each method's own noise-free selection
%                              (stability), i.e. the degradation caused
%                              by the noise only.
%
%   OUTPUT
%   ------
%   tracked      : struct array [4 x 5]; tracked(s, q).<method>(m), for the
%                  noisy conditions and each reference mode m, holds
%                  .found (logical), .order, .freq_est (Hz), .zeta_est (-),
%                  .MAC (-), .freq_err_pct and .damp_err_pct (signed, %),
%                  NaN where the mode is not recovered
%   baselineUsed : struct array, one element per excitation (4);
%                  baselineUsed(s).<method> holds the reference modes,
%                  .id = [f (Hz); zeta (-); phi (6 rows)] and .order
%
%   DEPENDENCIES: track_modes_vs_baseline.m; stabilisation_diagram.m
%                 (C-iLF/, fetched by get_cilf.m); no toolbox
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

if nargin < 6 || isempty(reference), reference = 'analytical'; end
assert(any(strcmpi(reference, {'analytical', 'own'})), 'reference must be ''analytical'' or ''own''.');

methodFields = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'iLF_Standard', 'iLF_Complex'};
freqTolPct  = 5;     % max relative frequency error accepted [%]
macMinTrack = 0.8;   % min MAC against the reference mode shape
noiseIdx = find(~strcmp(meta.snrLabels, 'NoNoise'));

tracked = struct();
baselineUsed = struct();
for s = 1:numel(meta.signalNames)
    for mf = 1:numel(methodFields)
        fld = methodFields{mf};
        if strcmpi(reference, 'analytical')
            ref = struct('id', [baseline.fn_true(:).'; baseline.zeta_true(:).'; baseline.Phi_norm_true], ...
                         'order', 1:numel(baseline.fn_true));
        else
            ref = stability(s).(fld).selectedModes;
        end
        baselineUsed(s).(fld) = ref;

        for q = noiseIdx
            idArr = results(s, q).(fld);
            [~, srt] = sort([idArr.order]);
            idArr = idArr(srt);
            sysIDReduced = stabilisation_diagram(idArr, '', 'off', stabParams, struct(), '', '', false, [], [], false);
            tracked(s, q).(fld) = track_modes_vs_baseline(sysIDReduced, ref.id(1, :), ref.id(2, :), ...
                ref.id(3:end, :), freqTolPct, macMinTrack);
        end
    end
    fprintf('Noise tracking done: signal=%s (reference: %s)\n', meta.signalNames{s}, reference);
end
end
