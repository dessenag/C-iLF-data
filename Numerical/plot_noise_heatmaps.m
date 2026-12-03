function plot_noise_heatmaps(D)
% PLOT_NOISE_HEATMAPS  Noise-tracking heatmaps per method (Figures 9-20).
%
%   plot_noise_heatmaps(D)
%
%   Figures 9-20 of [1]. Renders the per-method noise-tracking heatmaps
%   from noise_tracking_results.mat (no re-tracking). Called by main.m
%   (step 5); run main.m (or modal_noise_tracking.m) first.
%
%   Layout:
%     - 6 methods, laid out as 3 x 2 panels per figure in LaTeX;
%     - every panel is drawn at its printed size (0.32 of the elsarticle
%       3p text width, \includegraphics[width=\linewidth] in a
%       0.32\textwidth minipage; 5.66 x 5.6 cm), so the font sizes are the
%       sizes on the page; they follow a three-tier hierarchy (title,
%       axis labels, everything else) as in
%       plot_stabilised_modeshapes_all.m;
%     - each panel carries its own bold title (method label, quantity
%       symbol and excitation name, separated by double hyphens) and a
%       colorbar label (quantity and units) in addition to the LaTeX
%       caption, so every PNG can be read on its own;
%     - LaTeX interpreters are set as groot defaults (left set after the
%       call) and again on every object at the end, as in
%       plot_stabilised_modeshapes_all.m.
%
%   Rows = modes, columns = SNR [dB]. Grey means "no error" for all three
%   quantities. Signed percentage deviations (fn, zeta) use a diverging
%   orange (negative) / grey (zero) / blue (positive) scale; MAC cannot
%   exceed 1 (no error), so it uses the orange-to-grey half of the same
%   ramp, from orange (MAC = 0) to grey (MAC = 1). Colorbar ticks are fixed
%   per quantity (-5:1:5 / -50:10:50 / 0:0.1:1, the fn range being
%   +/- freqTolPct), so all panels of a given quantity share the same
%   scale. A white cell is a mode not recovered, marked by a "NaN" legend
%   swatch under the colorbar.
%
%   INPUT
%   -----
%   D : structure, fields:
%       .outDir - char, folder holding noise_tracking_results.mat (written
%                 by main.m), from which tracked, baselineUsed,
%                 signalNames, snrLabels, noiseIdxList and freqTolPct are
%                 loaded
%       .figDir - char, folder of the PDFs; created if missing
%       .auxDir - char, folder of the PNG and FIG files; created if missing
%
%   OUTPUT
%   ------
%   (none returned)
%   Files: for each excitation and each method with at least one
%          reference mode, three panels
%          noise_<Signal>_<Method>_{fn_error,zeta_error,mac}, as vector PDF
%          in D.figDir and as PNG (300 dpi) and FIG in D.auxDir
%          (up to 4 x 6 x 3 = 72 panels).
%   Command Window: one line per excitation and method.
%
%   DEPENDENCIES: none (base MATLAB; render_panel is a local function)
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
set(groot, 'defaultColorbarTickLabelInterpreter', 'latex');

workDir = D.outDir;
pdfDir  = D.figDir;
auxDir  = D.auxDir;
if ~isfolder(pdfDir), mkdir(pdfDir); end
if ~isfolder(auxDir), mkdir(auxDir); end

TEXTWIDTH_CM = 17.7;
PANEL_FRAC   = 0.32;
PANEL_W_CM   = PANEL_FRAC * TEXTWIDTH_CM;
PANEL_H_CM   = 5.6;

% Font-size hierarchy (three tiers, as fSize/fSaxis/fSleg in
% plot_stabilised_modeshapes_all.m: title largest, axis labels next,
% everything else smallest), set at the 1:1 print scale of the panel.
% fSleg is the floor and must be >= the caption font of the document.
fSleg  = 9;          % tick labels, colorbar ticks, in-cell values
fSaxis = fSleg + 1;  % axis labels (SNR [dB], Mode) and colorbar label
fStitle = fSaxis + 2; % panel title (method name)

D = load(fullfile(workDir, 'noise_tracking_results.mat'), 'tracked', 'baselineUsed', ...
    'signalNames', 'snrLabels', 'noiseIdxList', 'freqTolPct');
signalNames  = D.signalNames;
noiseIdxList = D.noiseIdxList;
nNoise       = numel(noiseIdxList);
snrValues    = cellfun(@(s) sscanf(s, 'SNR%ddB'), D.snrLabels(noiseIdxList));
nlLabels     = arrayfun(@(v) sprintf('%g', v), snrValues, 'UniformOutput', false);

methodFields = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'iLF_Standard', 'iLF_Complex'};
% Abbreviated for the in-panel title: the full "Standard iLF" /
% "Complex-valued iLF" labels, combined with the quantity symbol and
% excitation name, overflow the 5.664 cm panel width and get clipped on
% export (MATLAB titles do not wrap). "iLF" / "C-iLF" keep every title
% within the panel at fStitle without shrinking the font hierarchy.
methodLabels = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'iLF', 'C-iLF'};

CLIM_FN   = [-D.freqTolPct, D.freqTolPct];
CLIM_ZETA = [-50, 50];
CLIM_MAC  = [0, 1];

orangeC = [254, 97, 0] / 255;  blueC = [100, 143, 255] / 255;  grayC = [0.82 0.82 0.82];
n_half  = 128;
cmap_div = [linspace(orangeC(1), grayC(1), n_half)', linspace(orangeC(2), grayC(2), n_half)', linspace(orangeC(3), grayC(3), n_half)'; ...
            linspace(grayC(1), blueC(1), n_half)',   linspace(grayC(2), blueC(2), n_half)',   linspace(grayC(3), blueC(3), n_half)'];
% MAC cannot exceed 1, so it uses the orange -> grey half of the
% diverging ramp above: MAC = 0 (worst) is orange and MAC = 1 (no error)
% is grey, as for fn and zeta.
cmap_mac = [linspace(orangeC(1), grayC(1), 256)', linspace(orangeC(2), grayC(2), 256)', linspace(orangeC(3), grayC(3), 256)'];

TICKS_FN   = -D.freqTolPct : 1 : D.freqTolPct;   % -5:1:5
TICKS_ZETA = -50 : 10 : 50;
TICKS_MAC  = 0 : 0.1 : 1;

for s = 1:numel(signalNames)
    for mf = 1:numel(methodFields)
        fld = methodFields{mf};
        nModesFld = numel(D.baselineUsed(s).(fld).order);
        if nModesFld == 0, continue; end

        fMat = nan(nModesFld, nNoise); zMat = fMat; macMat = fMat;
        for qi = 1:nNoise
            trk = D.tracked(s, noiseIdxList(qi)).(fld);
            for m = 1:nModesFld
                if trk(m).found
                    fMat(m, qi)   = trk(m).freq_err_pct;
                    zMat(m, qi)   = trk(m).damp_err_pct;
                    macMat(m, qi) = trk(m).MAC;
                end
            end
        end
        rowLabels = arrayfun(@(m) sprintf('%d', m), 1:nModesFld, 'UniformOutput', false);

        % Panel title: "<Method> -- $<symbol>$ -- <Signal> excitation", bold.
        specs = {fMat,   CLIM_FN,   cmap_div, '%.1f', false, 'fn_error',   'Difference [\%]', TICKS_FN,   '$f_n$'; ...
                 zMat,   CLIM_ZETA, cmap_div, '%.1f', false, 'zeta_error', 'Difference [\%]', TICKS_ZETA, '$\zeta_n$'; ...
                 macMat, CLIM_MAC,  cmap_mac, '%.2f', true,  'mac',        'MAC [$-$]',       TICKS_MAC,  '$\phi_n$'};
        for k = 1:size(specs, 1)
            fig = figure('Color', 'w', 'Units', 'centimeters', ...
                'Position', [2 2 PANEL_W_CM PANEL_H_CM], 'Visible', 'off');
            ax = axes(fig);
            titleStr = sprintf('%s -- %s -- %s', methodLabels{mf}, specs{k,9}, signalNames{s});
            render_panel(ax, specs{k,1}, specs{k,2}, specs{k,3}, specs{k,4}, specs{k,5}, ...
                rowLabels, nlLabels, titleStr, specs{k,7}, specs{k,8}, fStitle, fSaxis, fSleg);
            % render_panel already sets every font size (title at fsTitle,
            % axis and colorbar labels at fsAxis, everything else at
            % fsLeg); this pass only re-asserts the LaTeX interpreter on
            % every object.
            set(findall(fig, '-property', 'Interpreter'), 'Interpreter', 'latex');

            baseName = sprintf('noise_%s_%s_%s', signalNames{s}, fld, specs{k,6});
            exportgraphics(fig, fullfile(pdfDir, baseName + ".pdf"), 'ContentType', 'vector', 'BackgroundColor', 'white');
            exportgraphics(fig, fullfile(auxDir, baseName + ".png"), 'Resolution', 300, 'BackgroundColor', 'white');
            savefig(fig, fullfile(auxDir, baseName + ".fig"));
            close(fig);
        end
        fprintf('Heatmaps saved: %s / %s\n', signalNames{s}, fld);
    end
end

end

%% ---------------------------------------------------------------------
% fsTitle = panel title (method name); fsAxis = axis labels (SNR [dB],
% Mode) and the colorbar label; fsLeg = every other text element (tick
% labels, colorbar ticks, in-cell values), the same three tiers as
% fSize/fSaxis/fSleg in plot_stabilised_modeshapes_all.m. Every
% text-bearing call below sets 'FontSize' and 'Interpreter' explicitly,
% even though the groot defaults set by the caller already cover the
% interpreter.
function render_panel(ax, data, cl, cmap, fmt, trim_unity, rowLabels, nlLabels, ...
    titleStr, cbLabel, cbTicks, fsTitle, fsAxis, fsLeg)
[nr, nc]  = size(data);
nan_mask  = isnan(data);
data_clip = min(max(data, cl(1)), cl(2));
data_clip(nan_mask) = cl(1);

h = imagesc(ax, data_clip);
set(h, 'AlphaData', double(~nan_mask));
set(ax, 'Color', 'white');
clim(ax, cl); colormap(ax, cmap);

cb = colorbar(ax);
cb.Label.Interpreter    = 'latex';   % set before String: a validation
                                      % pass under the default 'tex'
                                      % interpreter fails on '\%'
cb.Label.String         = cbLabel;
cb.FontSize             = fsLeg;
cb.TickLabelInterpreter = 'latex';
cb.Ticks                = cbTicks;   % fixed per quantity, not auto-generated
cb.Label.FontSize       = fsAxis;    % set after cb.FontSize, because
                                      % MATLAB re-derives the label size
                                      % whenever the colorbar FontSize
                                      % changes

set(ax, 'XTick', 1:nc, 'XTickLabel', nlLabels, 'YTick', 1:nr, 'YTickLabel', rowLabels, ...
    'YDir', 'reverse', 'FontSize', fsLeg, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'Layer', 'top');
xlabel(ax, 'SNR [dB]', 'FontSize', fsAxis, 'Interpreter', 'latex');
ylabel(ax, 'Mode', 'FontSize', fsAxis, 'Interpreter', 'latex');
title(ax, titleStr, 'FontSize', fsTitle, 'FontWeight', 'bold', 'Interpreter', 'latex');

hold(ax, 'on');
lineCol = [0.2 0.2 0.2];
for xi = 1.5:nc-0.5, plot(ax, [xi xi], [0.5 nr+0.5], '-', 'Color', lineCol, 'LineWidth', 0.5); end
for yi = 1.5:nr-0.5, plot(ax, [0.5 nc+0.5], [yi yi], '-', 'Color', lineCol, 'LineWidth', 0.5); end

% NaN legend swatch: a small white square with black outline, labelled
% "NaN", telling the reader that a white cell means "mode not
% identified", not "zero error" (zero error is grey). It is plotted at NaN
% coordinates, so it appears only as a legend entry.
hNaN = plot(ax, NaN, NaN, 's', 'MarkerFaceColor', 'white', 'MarkerEdgeColor', 'k', ...
    'MarkerSize', 6, 'DisplayName', 'NaN');
hold(ax, 'off');

% Positioned explicitly just under the colorbar (not 'southoutside' below
% the whole axes) so it never shrinks the heatmap itself. drawnow forces
% the colorbar's layout to finalise before its Position (normalized
% figure units) is read, which the axes-property changes above can
% otherwise leave stale.
drawnow;
lgd = legend(ax, hNaN, 'Box', 'on', 'Interpreter', 'latex');
lgd.FontSize = fsLeg;
legW = max(lgd.Position(3), 0.001); legH = max(lgd.Position(4), 0.001);
lgd.Position = [cb.Position(1) + (cb.Position(3) - legW) / 2, ...
                cb.Position(2) - legH - 0.03, legW, legH];

for r = 1:nr
    for c = 1:nc
        if ~nan_mask(r, c)
            v = sprintf(fmt, data(r, c));
            if trim_unity && str2double(v) == 1, v = '1'; end
            text(ax, c, r, v, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'FontSize', fsLeg, 'Color', 'k', 'Interpreter', 'latex');
        end
    end
end
end
