function plot_stabilised_comparison_all(D)
% PLOT_STABILISED_COMPARISON_ALL  Noise-free method comparison plots.
%
%   plot_stabilised_comparison_all(D)
%
%   Figures 4 and 6-8 of [1]: method-comparison dot plots (natural
%   frequency, damping ratio, MAC) of the stabilised, noise-free
%   identifications for all four excitations, and the shared legend.
%   Called by main.m (step 5).
%
%   For every signal, the modes selected on the noise-free stabilisation
%   diagrams [7] are read from stabilisation_results.mat for six
%   identification methods (N4SID [3], DMD [4], pLSCF [5], RFP [6],
%   standard iLF [2] and complex-valued iLF [1]) and matched to the
%   analytical 6-DoF baseline with match_to_baseline.m, a Hungarian-type
%   optimal assignment [8] on a combined frequency-error/MAC [9] cost.
%   Three panels per signal are drawn, one per quantity (fn, zeta, MAC),
%   with one marker per mode and the analytical value as a dash-dot
%   reference line; a fourth, standalone legend panel is exported once for
%   the whole figure set. Modes left unmatched are NaN and are not drawn.
%   Values outside the fixed y-range are pinned inside the violated limit
%   and labelled with their actual value and an arrow.
%
%   Layout:
%     - Every panel is drawn at its printed size, PANEL_FRAC = 0.48 of the
%       elsarticle 3p text width (2 x 2 grid of 0.48\textwidth minipages;
%       8.50 x 6.2 cm), with LaTeX interpreters everywhere and a minimum
%       font size FONT_MIN = 10 pt, so that after
%       \includegraphics[width=\linewidth] no text is smaller than the
%       caption font.
%     - The panels carry no legend. The seven entries (Mode 1-6 and
%       Analytical) are the same for every signal and panel, so a single
%       standalone legend panel, NoNoise_comparison_legend.pdf, is exported
%       once (section "Standalone legend" below). It has the same printed
%       size as the data panels and is subfigure (d) of the 2 x 2 grid:
%       (a) fn, (b) zeta, (c) MAC, (d) legend.
%     - The y-limits are fixed: [0 100] Hz for fn, [0.5 1] for MAC for
%       every signal, and [0.005 0.0185] for zeta, widened only if the
%       data demand it.
%
%   INPUT
%   -----
%   D : structure, fields:
%       .outDir - char, folder holding stabilisation_results.mat (written
%                 by main.m), from which are loaded
%                   baseline  : .fn_true (Hz), .zeta_true (-),
%                               .Phi_norm_true [nDoF x nModes]
%                   stability : (signal x noise level) struct array; one
%                               field per method holding
%                               .selectedModes.id, a matrix with one
%                               column per stabilised mode
%                               = [fn (Hz); zeta (-); mode shape]
%                   meta      : .signalNames and .snrLabels (cell arrays
%                               of char)
%       .figDir - char, folder of the PDFs; created if missing
%       .auxDir - char, folder of the PNG and FIG files; created if missing
%
%   OUTPUT
%   ------
%   (none returned)
%   Files: <Signal>_NoNoise_comparison_<fn|zeta|mac>.pdf in D.figDir:
%            12 vector PDFs (4 signals x 3 quantities) read by the
%            manuscript;
%          <Signal>_NoNoise_comparison_<fn|zeta|mac>.png (300 dpi) and
%            .fig in D.auxDir: raster and MATLAB-figure companions of the
%            same panels;
%          NoNoise_comparison_legend.pdf in D.figDir, .png and .fig in
%            D.auxDir: standalone legend panel, subfigure (d) of every
%            2 x 2 figure.
%   Command Window: one line per saved panel.
%
%   DEPENDENCIES: match_to_baseline.m (uses matchpairs, base MATLAB);
%                 MATLAB R2020a or later (exportgraphics, yline, savefig);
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
%     [2] G. Dessena and M. Civera, "Improved tangential interpolation-based
%         multi-input multi-output modal analysis of a full aircraft,"
%         European Journal of Mechanics - A/Solids, vol. 110, p. 105495,
%         2025, doi: 10.1016/j.euromechsol.2024.105495.
%     [3] P. Van Overschee and B. De Moor, "N4SID: Subspace algorithms for
%         the identification of combined deterministic-stochastic
%         systems," Automatica, vol. 30, no. 1, pp. 75-93, 1994,
%         doi: 10.1016/0005-1098(94)90230-5.
%     [4] P. J. Schmid, "Dynamic mode decomposition of numerical and
%         experimental data," Journal of Fluid Mechanics, vol. 656,
%         pp. 5-28, 2010, doi: 10.1017/S0022112010001217.
%     [5] B. Peeters, H. Van der Auweraer, P. Guillaume, and J. Leuridan,
%         "The PolyMAX frequency-domain method: a new standard for modal
%         parameter estimation?," Shock and Vibration, vol. 11, no. 3-4,
%         pp. 395-409, 2004, doi: 10.1155/2004/523692.
%     [6] M. H. Richardson and D. L. Formenti, "Global curve fitting of
%         frequency response measurements using the rational fraction
%         polynomial method," in Proceedings of the 3rd International
%         Modal Analysis Conference (IMAC), Orlando, FL, USA, 1985,
%         pp. 390-397.
%     [7] W. Heylen, S. Lammens, and P. Sas, Modal Analysis Theory and
%         Testing. Leuven, Belgium: Katholieke Universiteit Leuven, 1998.
%     [8] H. W. Kuhn, "The Hungarian method for the assignment problem,"
%         Naval Research Logistics Quarterly, vol. 2, no. 1-2, pp. 83-97,
%         1955, doi: 10.1002/nav.3800020109.
%     [9] R. J. Allemang and D. L. Brown, "A correlation coefficient for
%         modal vector analysis," in Proceedings of the 1st International
%         Modal Analysis Conference (IMAC), Orlando, FL, USA, 1982,
%         pp. 110-116.
% =========================================================================

workDir = D.outDir;
pdfDir  = D.figDir;
auxDir  = D.auxDir;
if ~isfolder(pdfDir), mkdir(pdfDir); end
if ~isfolder(auxDir), mkdir(auxDir); end

% --- Page/typography assumptions (elsarticle [final,3p,times]) --------
% <-- USER: change these values together with the LaTeX minipage widths if
%          the figure is re-laid out for a different page or column size.
TEXTWIDTH_CM = 17.7;      % 42 pc single-column text width
PANEL_FRAC   = 0.48;      % \includegraphics[width=\linewidth] in 0.48\textwidth (2 x 2 grid)
FONT_MIN     = 10;        % pt, >= caption font (\small = 9 pt at 10 pt base)
PANEL_W_CM   = PANEL_FRAC * TEXTWIDTH_CM;   % 8.50 cm
PANEL_H_CM   = 6.2;       % 2 x 2 grid: a slightly squarer panel than the 1 x 3 row (5.8 cm)

% Only the three variables needed are loaded: the modes selected on the
% stabilisation diagrams [7] by modal_stabilization.m, the analytical
% baseline and the case labels.
dump = load(fullfile(workDir, 'stabilisation_results.mat'), 'baseline', 'stability', 'meta');

% Analytical 6-DoF baseline that every identified mode is matched against.
fn_true   = dump.baseline.fn_true(:);
zeta_true = dump.baseline.zeta_true(:);
Phi_true  = dump.baseline.Phi_norm_true;
nModes    = numel(fn_true);

% Only the noise-free column is compared here; the noisy cases are the
% subject of the noise-tracking scripts.
qIdx = find(strcmp(dump.meta.snrLabels, 'NoNoise'), 1);

% Methods compared, in plotting order: N4SID [3], DMD [4], pLSCF [5],
% RFP [6], standard iLF [2] and complex-valued iLF [1]. The field names
% must match those of dump.stability; the ticks are the printed labels.
% <-- USER: add or remove a method by editing both lists consistently.
methodFields = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'iLF_Standard', 'iLF_Complex'};
methodTicks  = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'iLF', 'C-iLF'};
nMeth = numel(methodFields);

% <-- USER: subset or reorder the excitation signals to plot (names as in
%          dump.meta.signalNames).
signalList = {'Impulse', 'Random', 'Sine', 'Pink'};

% One colour and marker per mode, shared by every panel and by the
% standalone legend so that all subfigures read consistently.
% <-- USER: mode colours, markers and marker size.
modeCols = [ ...
    0.13 0.09 0.33;   % Mode 1 - dark navy
    0.55 0.90 0.25;   % Mode 2 - light green
    0.55 0.08 0.10;   % Mode 3 - dark red
    0.10 0.45 0.72;   % Mode 4 - blue
    0.95 0.60 0.10;   % Mode 5 - orange
    0.50 0.25 0.60];  % Mode 6 - purple
modeMarkers = {'o', 's', 'd', '^', 'v', 'p'};
MS = 5.5;

% One set of three panels per excitation signal.
for ss = 1:numel(signalList)
    sigName = signalList{ss};
    sIdx = find(strcmp(dump.meta.signalNames, sigName), 1);

    % Match each method's stabilised modes to the baseline (optimal
    % assignment [8] on frequency error and MAC [9]); modes left unmatched
    % stay NaN and are not drawn.
    fMat = nan(nModes, nMeth); zMat = fMat; macMat = fMat;
    for mIdx = 1:nMeth
        sm = dump.stability(sIdx, qIdx).(methodFields{mIdx}).selectedModes;
        [fM, zM, macM] = match_to_baseline(sm.id(1, :), sm.id(2, :), ...
            sm.id(3:end, :), fn_true, zeta_true, Phi_true);
        fMat(:, mIdx) = fM(:); zMat(:, mIdx) = zM(:); macMat(:, mIdx) = macM(:);
    end

    % Damping window: shared default, widened only if the data demand it
    % <-- USER: default damping window [0.005 0.0185].
    zLim = [min(0.005,  min(zMat(:)) * 0.95), max(0.0185, max(zMat(:)) * 1.05)];

    % Three panels per signal (fn, zeta, MAC): 'ref' holds the analytical
    % values drawn as dash-dot lines and 'ylim' the fixed printed ranges.
    % <-- USER: y-limits of the fn and MAC panels.
    panels = struct( ...
        'tag',  {'fn',                     'zeta',                'mac'}, ...
        'data', {fMat,                     zMat,                  macMat}, ...
        'ref',  {fn_true,                  zeta_true,             1}, ...
        'ylab', {'Natural frequency [Hz]', 'Damping ratio [$-$]', 'MAC [$-$]'}, ...
        'ylim', {[0 100],                  zLim,                  [0.5 1]});

    for p = 1:numel(panels)
        % The figure is created at the printed panel size so that every
        % font is exported at its final size (no rescaling by LaTeX).
        fig = figure('Color', 'w', 'Units', 'centimeters', ...
            'Position', [2 2 PANEL_W_CM PANEL_H_CM]);
        ax = axes(fig); hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');

        % Analytical reference lines, kept out of any legend.
        for r = panels(p).ref(:).'
            yline(ax, r, 'k-.', 'LineWidth', 0.7, 'HandleVisibility', 'off');
        end

        % Clipping is switched off on the markers: with the MAC panel fixed
        % to [0.5 1], perfect (MAC = 1) identifications sit exactly on the
        % upper axis limit and MATLAB's default clipping crops half of the
        % marker against the box edge, making a correct result look like a
        % blank plot. Clipping='off' guarantees every marker is fully
        % visible regardless of where it falls relative to the fixed range.
        % Values outside the fixed range (e.g. a MAC of 0.48 on the [0.5 1]
        % panel) are pinned just inside the violated limit and labelled
        % with their actual value and an arrow pointing out of the range,
        % so the limits stay unchanged and nothing is hidden.
        yl  = panels(p).ylim;  pad = 0.04 * diff(yl);
        h = gobjects(1, nModes + 1);
        for i = 1:nModes
            yv  = panels(p).data(i, :);
            lo  = yv < yl(1);  hi = yv > yl(2);
            yPl = yv;  yPl(lo) = yl(1) + pad;  yPl(hi) = yl(2) - pad;
            h(i) = plot(ax, 1:nMeth, yPl, modeMarkers{i}, ...
                'MarkerSize', MS, 'MarkerFaceColor', modeCols(i, :), ...
                'MarkerEdgeColor', modeCols(i, :) * 0.6, 'LineStyle', 'none', ...
                'Clipping', 'off', 'DisplayName', sprintf('Mode %d', i));
            for j = find(lo | hi)
                if lo(j), arr = '$\downarrow$'; va = 'bottom'; else, arr = '$\uparrow$'; va = 'top'; end
                text(ax, j - 0.12, yPl(j), sprintf('%s\\,%.2f', arr, yv(j)), ...
                    'HorizontalAlignment', 'right', 'VerticalAlignment', va, ...
                    'FontSize', FONT_MIN, 'Interpreter', 'latex', 'Color', modeCols(i, :) * 0.6);
            end
        end
        % Invisible proxy line so that 'Analytical' can appear in a legend.
        h(end) = plot(ax, NaN, NaN, 'k-.', 'LineWidth', 0.7, 'DisplayName', 'Analytical');

        % Axis cosmetics at the printed font size with LaTeX interpreters.
        xlim(ax, [0.5, nMeth + 0.5]);
        xticks(ax, 1:nMeth); xticklabels(ax, methodTicks);
        xtickangle(ax, 45);
        ylim(ax, panels(p).ylim);
        ylabel(ax, panels(p).ylab, 'FontSize', FONT_MIN, 'Interpreter', 'latex');
        set(ax, 'FontSize', FONT_MIN, 'TickLabelInterpreter', 'latex', 'Layer', 'top');

        % No legend here: see the standalone legend block after the loop.
        % 'DisplayName' is kept on the handles so the .fig files remain
        % self-describing if a legend is switched on interactively.

        % Force every text object to LaTeX and FONT_MIN, whatever its default.
        set(findall(fig, '-property', 'Interpreter'), 'Interpreter', 'latex');
        set(findall(fig, '-property', 'FontSize'), 'FontSize', FONT_MIN);

        % Vector PDF for the manuscript; png and fig companions for inspection.
        try, fig.Theme = 'light'; catch, end  % figures follow the OS appearance on R2025a+
        baseName = sigName + "_NoNoise_comparison_" + panels(p).tag;
        exportgraphics(fig, fullfile(pdfDir, baseName + ".pdf"), 'ContentType', 'vector');
        exportgraphics(fig, fullfile(auxDir, baseName + ".png"), 'Resolution', 300);
        savefig(fig, fullfile(auxDir, baseName + ".fig"));
        fprintf('Saved: %s (pdf -> Figures/, png+fig -> Figures/matlab/)\n', baseName);
        close(fig);
    end
end

%% --- Standalone legend panel (fourth subfigure of every 2 x 2 figure) ---
% The legend is drawn as a figure of the same size as the data
% panels (PANEL_W_CM x PANEL_H_CM), at the printed font size FONT_MIN, with
% the same markers, colours and line style. The seven entries are laid out
% in two columns (4 + 3 rows) and centred in the panel. The PDF is not
% cropped to the legend box: an invisible full-panel axes with white
% corner markers pins the bounding box to the whole panel, so LaTeX can
% include it with the same \includegraphics[width=\linewidth] in a
% 0.48\textwidth minipage and the four subfigures line up as a clean
% 2 x 2 grid with (d) = legend.
fig_leg = figure('Color', 'w', 'Units', 'centimeters', ...
    'Position', [2 2 PANEL_W_CM PANEL_H_CM]);
ax_leg = axes(fig_leg, 'Units', 'normalized', 'Position', [0 0 1 1]);
hold(ax_leg, 'on');
% Proxy handles with exactly the styling of the data panels; nothing is
% drawn, they only feed the legend entries.
h_leg = gobjects(1, nModes + 1);
for i = 1:nModes
    h_leg(i) = plot(ax_leg, NaN, NaN, modeMarkers{i}, ...
        'MarkerSize', MS, 'MarkerFaceColor', modeCols(i, :), ...
        'MarkerEdgeColor', modeCols(i, :) * 0.6, 'LineStyle', 'none', ...
        'DisplayName', sprintf('Mode %d', i));
end
h_leg(end) = plot(ax_leg, NaN, NaN, 'k-.', 'LineWidth', 0.7, 'DisplayName', 'Analytical');
xlim(ax_leg, [0 1]); ylim(ax_leg, [0 1]);
set(ax_leg, 'Visible', 'off');
% White corner markers pin the exported bounding box to the full panel.
plot(ax_leg, [0 1 0 1], [0 0 1 1], 's', 'MarkerSize', 1, ...
    'MarkerEdgeColor', 'w', 'MarkerFaceColor', 'w', 'HandleVisibility', 'off');

% Two-column legend, centred in the panel once its box size is known
% (hence the drawnow before reading lgd.Position).
lgd = legend(ax_leg, h_leg, 'Interpreter', 'latex', 'FontSize', FONT_MIN, ...
    'NumColumns', 2, 'Orientation', 'vertical');
lgd.Box = 'on';
lgd.ItemTokenSize = [18 18];
lgd.Units = 'normalized';
lgd.Location = 'none';
drawnow;
lgd.Position = [0.5 - lgd.Position(3)/2, 0.5 - lgd.Position(4)/2, ...
    lgd.Position(3), lgd.Position(4)];

set(findall(fig_leg, '-property', 'Interpreter'), 'Interpreter', 'latex');
set(findall(fig_leg, '-property', 'FontSize'), 'FontSize', FONT_MIN);

% Same three outputs as the data panels, under a signal-independent name.
legName = "NoNoise_comparison_legend";
exportgraphics(fig_leg, fullfile(pdfDir, legName + ".pdf"), 'ContentType', 'vector');
exportgraphics(fig_leg, fullfile(auxDir, legName + ".png"), 'Resolution', 300);
savefig(fig_leg, fullfile(auxDir, legName + ".fig"));
fprintf('Saved: %s (pdf -> Figures/, png+fig -> Figures/matlab/)\n', legName);
close(fig_leg);

end
