function plot_stabilised_modeshapes_all(D)
% PLOT_STABILISED_MODESHAPES_ALL  Noise-free mode-shape overlays (Figure 3).
%
%   plot_stabilised_modeshapes_all(D)
%
%   Figure 3 of [1]: mode-shape overlays of the stabilised, noise-free case
%   for the signals in signalList (set in the code; 'Impulse' only, as in
%   the paper) and the 6 methods, using the stable poles selected in
%   modal_stabilization.m. Shapes are matched to the analytical baseline
%   with match_to_baseline.m (Hungarian), sign-aligned to it, and their
%   real parts are normalised to unit maximum for plotting. Called by
%   main.m (step 5); run main.m (or modal_identification.m and
%   modal_stabilization.m) first.
%
%   Layout: 1 x 7 tiledlayout, with the 6 mode tiles in columns 1-6 and
%   the legend in its own tile (column 7). The figure is rendered 38 cm
%   wide (7 cm high) and shrunk by \includegraphics to the printed column
%   width, so the source fonts (title 20 pt, axis labels 18 pt, ticks and
%   legend 16 pt) are set large enough to print no smaller than the
%   caption. LaTeX interpreters are set as groot defaults (left set after
%   the call).
%
%   INPUT
%   -----
%   D : structure, fields:
%       .outDir - char, folder holding stabilisation_results.mat (written
%                 by main.m; an error is raised if it is missing), from
%                 which baseline (.fn_true, Hz; .zeta_true, -;
%                 .Phi_norm_true, [nDoF x nModes]), stability and meta are
%                 loaded
%       .figDir - char, folder of the PDF; created if missing
%       .auxDir - char, folder of the PNG and FIG files; created if missing
%
%   OUTPUT
%   ------
%   (none returned)
%   Files: <Signal>_NoNoise_stab_modeshapes.pdf (vector) in D.figDir and
%          <Signal>_NoNoise_stab_modeshapes.png (300 dpi) and .fig in
%          D.auxDir, one set per signal in signalList.
%   Command Window: one line per saved figure.
%
%   DEPENDENCIES: match_to_baseline.m (uses matchpairs, base MATLAB);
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

set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');

workDir = D.outDir;
pdfDir  = D.figDir;
auxDir  = D.auxDir;
if ~isfolder(pdfDir), mkdir(pdfDir); end
if ~isfolder(auxDir), mkdir(auxDir); end

fName = fullfile(workDir, 'stabilisation_results.mat');
assert(isfile(fName), '%s not found. Run main.m first.', fName);
dump = load(fName, 'baseline', 'stability', 'meta');

fn_true   = dump.baseline.fn_true(:);
zeta_true = dump.baseline.zeta_true(:);
Phi_true  = dump.baseline.Phi_norm_true;
nModes    = numel(fn_true);
nDOF      = size(Phi_true, 1);
qIdx      = find(strcmp(dump.meta.snrLabels, 'NoNoise'), 1);

signalList = {'Impulse'};          % add 'Random', 'Sine', 'Pink' if needed

% pLSCF = polyreference least-squares complex frequency-domain method
methodFields = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'iLF_Standard', 'iLF_Complex'};
methodLabels = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'Standard iLF', 'Complex iLF'};
nMeth = numel(methodFields);

cols    = lines(nMeth);
markers = {'o', 's', 'd', '^', 'v', '>', '<'};
xDOF    = 0:nDOF;                   % include the mount end (DoF 0)

fSize  = 20;       % mode-title font
fSaxis = fSize - 2; % axis-label font
fSleg  = fSize - 4; % tick-label and legend font

for ss = 1:numel(signalList)
    sigName = signalList{ss};
    sIdx = find(strcmp(dump.meta.signalNames, sigName), 1);

    % --- Baseline-matched stabilised mode shapes, per method
    phiAll = nan(nDOF, nModes, nMeth);
    for mIdx = 1:nMeth
        sm = dump.stability(sIdx, qIdx).(methodFields{mIdx}).selectedModes;
        [~, ~, ~, ~, phiM] = match_to_baseline(sm.id(1, :), sm.id(2, :), ...
            sm.id(3:end, :), fn_true, zeta_true, Phi_true);
        phiAll(:, :, mIdx) = phiM;
    end

    %% ===================================================================
    %  FIGURE: 6 mode tiles (columns 1-6) + legend tile (column 7)
    % ====================================================================
    fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 38 7]);
    tl = tiledlayout(fig, 1, 7, 'TileSpacing', 'compact', 'Padding', 'compact');

    for i = 1:nModes
        ax = nexttile(tl, i);
        hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');

        % Baseline (analytical)
        plot(ax, xDOF, [0; Phi_true(:, i)], 'k-', 'LineWidth', 1.8, ...
            'Marker', 'p', 'MarkerFaceColor', 'k', 'MarkerSize', 7);

        % Identified methods
        for mIdx = 1:nMeth
            phi = real(phiAll(:, i, mIdx));
            if all(isnan(phi)), continue; end          % mode not identified
            if sum(phi .* Phi_true(:, i), 'omitnan') < 0   % sign-align to baseline
                phi = -phi;
            end
            phi = phi / max(abs(phi));                  % unit-max normalise
            plot(ax, xDOF, [0; phi], '--', 'Color', cols(mIdx, :), ...
                'LineWidth', 1.1, 'Marker', markers{mIdx}, ...
                'MarkerFaceColor', cols(mIdx, :), 'MarkerSize', 4.5);
        end

        ax.FontSize = fSleg;
        xlim(ax, [0, nDOF]); xticks(ax, xDOF);
        ylim(ax, [-1.2, 1.2]);
        yticks(ax, -1:.5:1)
        xlabel(ax, 'DoF', 'FontSize', fSaxis);
        if i == 1
            ylabel(ax, 'Displacement [$-$]', 'FontSize', fSaxis);
        else
            yticklabels(ax, {});   % shared y-scale; declutter the narrow tiles
        end
        title(ax, sprintf('Mode %d', i), 'Interpreter', 'latex', 'FontSize', fSize);
        xtickangle(ax, 0)
    end

    % --- Legend in its own tile (column 7)
    axLeg = nexttile(tl, 7);
    hold(axLeg, 'on');
    h = gobjects(1, nMeth + 1);
    h(1) = plot(axLeg, NaN, NaN, 'k-', 'LineWidth', 1.8, 'Marker', 'p', ...
        'MarkerFaceColor', 'k', 'MarkerSize', 7);
    for mIdx = 1:nMeth
        h(mIdx + 1) = plot(axLeg, NaN, NaN, '--', 'Color', cols(mIdx, :), ...
            'LineWidth', 1.1, 'Marker', markers{mIdx}, ...
            'MarkerFaceColor', cols(mIdx, :), 'MarkerSize', 4.5);
    end
    axis(axLeg, 'off');
    lgd = legend(axLeg, h, [{'Baseline'}, methodLabels], 'Location', 'west');
    lgd.Box = 'off';
    set(lgd, 'Interpreter', 'latex', 'FontSize', fSleg);

    set(findall(fig, '-property', 'Interpreter'), 'Interpreter', 'latex');

    %% ===================================================================
    %  SAVE: pdf -> D.figDir, png and fig -> D.auxDir
    % ====================================================================
    baseName = sigName + "_NoNoise_stab_modeshapes";
    exportgraphics(fig, fullfile(pdfDir, baseName + ".pdf"), 'ContentType', 'vector');
    exportgraphics(fig, fullfile(auxDir, baseName + ".png"), 'Resolution', 300);
    savefig(fig, fullfile(auxDir, baseName + ".fig"));
    fprintf('Saved: %s\n', baseName);
    close(fig);
end
end
