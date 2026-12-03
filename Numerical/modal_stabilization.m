function stability = modal_stabilization(data, results, meta, stabParams, selection, published, resDir)
% MODAL_STABILIZATION  Stabilisation diagrams and noise-free pole selection.
%
%   stability = modal_stabilization(data, results, meta, stabParams, ...
%                                   selection, published, resDir)
%
%   Builds the stabilisation diagrams and performs the pole selection on
%   the noise-free data of the paper (Sections 3.1-3.2 of [1]): one diagram
%   per excitation and method (4 x 6). Called by main.m (step 3); the
%   selected poles are saved by main.m in Output/stabilisation_results.mat
%   and give Figures 3, 4 and 6-8 (plot_stabilised_modeshapes_all.m,
%   plot_stabilised_comparison_all.m) and the reference of the noise
%   tracking when REFERENCE = 'own'.
%
%   A pole is stable when, relative to its closest pole at the previous
%   order, |df|/f <= stabParams.dfr, |dzeta|/zeta <= stabParams.dz and
%   MAC >= stabParams.dMAC; it must also have zeta in [d_min, d_max] and
%   recur within epsilon Hz at no fewer than NumMAC other orders.
%
%   When MATLAB runs without a display (batch mode or no desktop),
%   'review' and 'manual' are replaced by 'stored' with a warning.
%
%   INPUT
%   -----
%   data       : struct array [nSignals x nSNR] (4 x 5), as in
%                data/benchmark_data.mat; the noise-free column ('NoNoise')
%                is used: .FRF (complex [6 x 1 x Nf], accelerance) and
%                .freq (vector [Nf], Hz), whose channel-mean FRF magnitude
%                is drawn under each diagram
%   results    : struct array [nSignals x nSNR] from modal_identification,
%                one field per method (N4SID, DMD, pLSCF, RFP,
%                iLF_Standard, iLF_Complex), each a struct array over the
%                model orders with .order and .ident = [f_n (Hz);
%                zeta (-); mode shape (6 rows)]
%   meta       : structure, fields .signalNames and .snrLabels (cell
%                arrays of char)
%   stabParams : structure of stability criteria (stored in
%                data/published_selection.mat), fields .dfr and .dz
%                (relative changes), .dMAC (MAC threshold, -), .d_min and
%                .d_max (damping-ratio bounds), .epsilon (Hz), .NumMAC
%                (number of orders); see C-iLF/stabilisation_diagram.m
%   selection  : char, 'review', 'manual' or 'stored' (case-insensitive)
%       'review' - the diagram and the Mode Selection Panel open with the
%                  poles selected in the paper already picked (green
%                  circles); press Done to accept them or edit the
%                  selection first (click a pole to add it, Delete
%                  Selected to remove one)
%       'manual' - the same, starting from an empty selection, as in the
%                  paper: click one stable pole per mode, preferably at
%                  the highest stable order, then Done
%       'stored' - no window; the poles selected in the paper (published)
%                  are picked programmatically
%   published  : structure loaded from data/published_selection.mat
%                (selection of the paper); uses
%                .selection(s).<method>.order and .id (row 1 = f_n, Hz)
%   resDir     : char, folder for the exported diagrams ('review' and
%                'manual'), created if missing; not used with 'stored'
%
%   OUTPUT
%   ------
%   stability : struct array [nSignals x 1], one field per method, each a
%               structure with fields
%       .sysIDReduced  - stable poles per order (struct array)
%       .clusterData   - [order, f (Hz), zeta] of the stable poles
%       .modeStab      - stability checks per order (struct array)
%       .selectedModes - selected poles: .id = [f_n (Hz); zeta (-); mode
%                        shape] one column per pole, .order
%   With 'review' or 'manual', each diagram is written to resDir as
%   <Signal>_<method> by C-iLF/stabilisation_diagram.m (FIG, PNG, TIFF and
%   PDF). Progress is printed to the Command Window.
%
%   DEPENDENCIES: C-iLF/stabilisation_diagram.m (fetched by get_cilf.m);
%                 no toolbox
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

selection = lower(selection);
assert(any(strcmp(selection, {'review', 'manual', 'stored'})), ...
    'selection must be ''review'', ''manual'' or ''stored''.');
if ~strcmp(selection, 'stored') && (batchStartupOptionUsed || ~usejava('desktop'))
    warning('modal_stabilization:noDisplay', ...
        'No display available: SELECTION = ''%s'' replaced by ''stored''.', selection);
    selection = 'stored';
end

methodFields = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'iLF_Standard', 'iLF_Complex'};
methodLabels = {'N4SID', 'DMD', 'pLSCF', 'RFP (orthogonal)', 'Standard iLF', 'Complex-valued iLF'};
q = find(strcmp(meta.snrLabels, 'NoNoise'), 1);
if ~strcmp(selection, 'stored') && ~isfolder(resDir), mkdir(resDir); end

stability = struct();
for s = 1:numel(meta.signalNames)
    FRF_s  = data(s, q).FRF;
    psdData = struct('fr_axis', data(s, q).freq(:), ...
        'data', squeeze(mean(abs(FRF_s(:, 1, :)), 1)), 'chan', {{'Mean FRF (6 ch.)'}});

    for mf = 1:numel(methodFields)
        fld = methodFields{mf};
        idArr = results(s, q).(fld);
        [~, srt] = sort([idArr.order]);          % ascending, uniformly spaced orders
        idArr = idArr(srt);

        sel = published.selection(s).(fld);
        picks = [sel.order(:), sel.id(1, :).'];  % [order, f (Hz)] of the paper

        switch selection
            case 'stored'
                [sysIDReduced, clusterData, modeStab, selectedModes] = stabilisation_diagram( ...
                    idArr, '', 'off', stabParams, psdData, '', '', false, [], [], false, picks);
            otherwise
                if strcmp(selection, 'manual'), picks = []; end
                plotTitle = sprintf('%s excitation, %s (no noise)', meta.signalNames{s}, methodLabels{mf});
                fprintf('Stabilisation diagram %s / %s: select the modes, then press Done.\n', ...
                    meta.signalNames{s}, methodLabels{mf});
                [sysIDReduced, clusterData, modeStab, selectedModes] = stabilisation_diagram( ...
                    idArr, fullfile(resDir, sprintf('%s_%s', meta.signalNames{s}, fld)), 'stab', ...
                    stabParams, psdData, '', plotTitle, true, 14, 'none', true, picks);
                close all;
        end

        stability(s, 1).(fld) = struct('sysIDReduced', sysIDReduced, 'clusterData', clusterData, ...
            'modeStab', modeStab, 'selectedModes', selectedModes);
        fprintf('Stabilisation done: signal=%s, method=%s, %d mode(s) selected\n', ...
            meta.signalNames{s}, fld, numel(selectedModes.order));
    end
end
end
