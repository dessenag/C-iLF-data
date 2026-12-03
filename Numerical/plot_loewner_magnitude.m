function plot_loewner_magnitude(D, data, meta)
% PLOT_LOEWNER_MAGNITUDE  Loewner-matrix magnitude maps (Figure 5).
%
%   plot_loewner_magnitude(D, data, meta)
%
%   Figure 5 of [1]: magnitude pattern of the Loewner matrix built from the
%   noise-free impulse FRF of the 6-DoF benchmark under the ODD&EVEN
%   (complex) and ODD&EVEN (real) partitions, with the same random
%   tangential directions, and their entry-wise difference (real matrix
%   reduced to the Frobenius norms of its 2 x 2 blocks). The construction
%   is that of iLF.m of C-iLF, reproduced here (iLF.m is not called). The
%   singular-value decay and the agreement statistics quoted in the paper
%   are printed to the console. Called by main.m (step 5). The random
%   generator is seeded locally and its previous state is restored.
%
%   INPUT
%   -----
%   D    : structure, fields .figDir (char, folder of the PDF) and .auxDir
%          (char, folder of the PNG and FIG); created if missing
%   data : struct array as in data/benchmark_data.mat; only data(1, 1)
%          (impulse, no noise) is used: .FRF (complex [P x M x Nf],
%          accelerance FRF, P = 6 outputs, M = 1 input) and .freq
%          (vector [Nf], Hz)
%   meta : structure, field .ILF_SEED (seed of the tangential directions,
%          42)
%
%   OUTPUT
%   ------
%   (none returned)
%   Files: Impulse_NoNoise_Loewner_magnitude.pdf (vector) in D.figDir;
%          Impulse_NoNoise_Loewner_magnitude.png (300 dpi) and .fig in
%          D.auxDir.
%   Command Window: sizes of the two Loewner matrices, sigma_12/sigma_1,
%          the first k with sigma_k/sigma_1 < 1e-10 for each partition,
%          and the percentage of entries whose magnitudes agree within 0.1
%          and 0.2 decades.
%
%   DEPENDENCIES: none (base MATLAB)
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

d = data(1, 1);
Hi = d.FRF; si = 1j * d.freq(:); N = numel(si); P = size(Hi, 1); M = size(Hi, 2);

% --- ODD&EVEN (complex): construction of iLF.m, same seed ---
idx1 = 1:2:N; idx2 = 2:2:N; mu = si(idx1); la = si(idx2);
rngPrev = rng;
rng(meta.ILF_SEED, 'twister');
L = randn(numel(mu), P); R = randn(M, numel(la));
rng(rngPrev);
V = zeros(numel(mu), M); W = zeros(P, numel(la));
for i = 1:numel(mu), V(i, :) = L(i, :) * Hi(:, :, idx1(i)); end
for j = 1:numel(la), W(:, j) = Hi(:, :, idx2(j)) * R(:, j); end
den = mu * ones(1, numel(la)) - ones(numel(mu), 1) * la.';
LLc = (V * R - L * W) ./ den;

% --- ODD&EVEN (real): conjugate append + unitary transform (iLF.m) ---
mu2 = zeros(2 * numel(mu), 1); mu2(1:2:end) = mu; mu2(2:2:end) = conj(mu);
la2 = zeros(2 * numel(la), 1); la2(1:2:end) = la; la2(2:2:end) = conj(la);
V2 = zeros(2 * numel(mu), M); V2(1:2:end, :) = V; V2(2:2:end, :) = conj(V);
W2 = zeros(P, 2 * numel(la)); W2(:, 1:2:end) = W; W2(:, 2:2:end) = conj(W);
L2 = zeros(2 * numel(mu), P); L2(1:2:end, :) = L; L2(2:2:end, :) = conj(L);
R2 = zeros(M, 2 * numel(la)); R2(:, 1:2:end) = R; R2(:, 2:2:end) = conj(R);
den2 = mu2 * ones(1, numel(la2)) - ones(numel(mu2), 1) * la2.';
LLr0 = (V2 * R2 - L2 * W2) ./ den2;
TL = kron(eye(numel(mu)), (1 / sqrt(2)) * [1, 1; -1j, 1j]);
TR = kron(eye(numel(la)), (1 / sqrt(2)) * [1, 1j; 1, -1j]);
LLr = real(TL * LLr0 * TR);

% --- singular values and agreement statistics (console) ---
sc = svd(LLc); sr = svd(LLr);
fprintf('Loewner matrix: complex %d x %d, real %d x %d\n', size(LLc), size(LLr));
fprintf('  sigma_12/sigma_1: complex %.2e, real %.2e\n', sc(12) / sc(1), sr(12) / sr(1));
fprintf('  first k with sigma_k/sigma_1 < 1e-10: complex %d, real %d\n', ...
    find(sc / sc(1) < 1e-10, 1), find(sr / sr(1) < 1e-10, 1));
nL = numel(mu); nR = numel(la);
blk = sqrt(squeeze(sum(sum(reshape(LLr.^2, 2, nL, 2, nR), 1), 3)));   % nL x nR block norms
mapC = log10(abs(LLc) / max(abs(LLc(:))));
mapR = log10(abs(LLr) / max(abs(LLr(:))));
mapD = mapC - log10(blk / max(blk(:)));
fprintf('  entries within 0.1 decade: %.1f %%, within 0.2 decades: %.1f %%\n', ...
    100 * mean(abs(mapD(:)) < 0.1), 100 * mean(abs(mapD(:)) < 0.2));

% --- figure: two magnitude maps (shared scale) and their difference ---
% Same proportions as the Cauchy-factor figure (Figure 1 of the paper):
% three square panels, colour bars outside the panels.
FS = 16;                                    % title size; labels FS-2, ticks FS-4
Wf = 24.2; Hf = 7.6; sq = 5.76; y0 = 1.1;   % cm
xs = [1.0, 7.75, 16.4]; xcb = [13.7, 22.35];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [1 1 Wf Hf], 'Visible', 'off', 'ToolBar', 'none');
maps = {mapC, mapR, mapD};
ttl  = {'ODD&EVEN (complex)', 'ODD&EVEN (real)', ['Difference (complex ' char(8722) ' real)']};
cls  = {[-10 0], [-10 0], [-1 1]};
ax = gobjects(1, 3);
for p = 1:3
    ax(p) = axes(fig, 'Units', 'centimeters', 'Position', [xs(p) y0 sq sq]);
    imagesc(ax(p), maps{p}); clim(ax(p), cls{p});
    set(ax(p), 'DataAspectRatio', [1 1 1], 'YDir', 'reverse', 'Layer', 'top', 'Box', 'on', ...
        'XLim', [0.5 size(maps{p}, 2) + 0.5], 'YLim', [0.5 size(maps{p}, 1) + 0.5]);
    title(ax(p), ttl{p}, 'FontSize', FS, 'Interpreter', 'tex', 'FontWeight', 'normal', ...
        'FontName', 'Times New Roman');
    ax(p).Toolbar.Visible = 'off';
end
cb = colorbar(ax(2)); cb.Units = 'centimeters'; cb.Position = [xcb(1) y0 0.33 sq];
cb.Label.Interpreter = 'latex';
cb.Label.String = '$\log_{10}(|\mathrm{L}_{\alpha\beta}|/\max|\mathrm{L}_{\alpha\beta}|)$';
cb.Label.FontSize = FS - 2; cb.FontSize = FS - 4;
cb3 = colorbar(ax(3)); cb3.Units = 'centimeters'; cb3.Position = [xcb(2) y0 0.33 sq];
cb3.Label.Interpreter = 'latex'; cb3.Label.String = '$\Delta \log_{10}$';
cb3.Label.FontSize = FS - 2; cb3.FontSize = FS - 4;
for p = 1:3, ax(p).Position = [xs(p) y0 sq sq]; end         % colour bars shrink axes: restore
set(findall(fig, '-property', 'Interpreter', '-not', 'Type', 'text'), 'Interpreter', 'latex');
set(findall(fig, '-property', 'TickLabelInterpreter'), 'TickLabelInterpreter', 'latex');
set(ax, 'FontSize', FS - 4);

if ~isfolder(D.figDir), mkdir(D.figDir); end
if ~isfolder(D.auxDir), mkdir(D.auxDir); end
set(fig, 'PaperUnits', 'centimeters', 'PaperSize', [Wf Hf], 'PaperPosition', [0 0 Wf Hf]);
exportgraphics(fig, fullfile(D.figDir, 'Impulse_NoNoise_Loewner_magnitude.pdf'), 'ContentType', 'vector');
exportgraphics(fig, fullfile(D.auxDir, 'Impulse_NoNoise_Loewner_magnitude.png'), 'Resolution', 300);
savefig(fig, fullfile(D.auxDir, 'Impulse_NoNoise_Loewner_magnitude.fig'));
close(fig);
fprintf('Saved: Impulse_NoNoise_Loewner_magnitude\n');
end
