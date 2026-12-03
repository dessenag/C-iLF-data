function ok = check_against_paper(stability, tracked, published, publishedNoise, meta)
% CHECK_AGAINST_PAPER  Compare the results of main.m with those of the paper.
%
%   ok = check_against_paper(stability, tracked, published, publishedNoise, meta)
%
%   Called by main.m (Section 7, check against the paper). It compares:
%     - the noise-free selection (stability) with data/published_selection.mat
%       (natural frequency, damping ratio and mode shape of every selected
%       pole, Sections 3.1-3.2 and Figures 3, 4 and 6-8 of [1]);
%     - the noise tracking against the analytical modes (tracked) with
%       data/published_noise_tracking.mat (Section 3.3 and Figures 9-20
%       of [1]). This check is skipped when tracked is empty, as main.m
%       does when REFERENCE = 'own'.
%   With DATA = 'stored' and SELECTION = 'stored' or 'review' (accepted as
%   proposed), both agree to machine precision. Any difference is printed
%   to the Command Window, per excitation and method. Selected poles are
%   compared with a relative tolerance of 1e-8 and the noise maps with an
%   absolute tolerance of 1e-6. The six methods checked are N4SID, DMD,
%   pLSCF, RFP, iLF_Standard and iLF_Complex.
%
%   INPUT
%   -----
%   stability      : struct array, one element per excitation (4), output
%                    of modal_stabilization.m; stability(s).<method>
%                    .selectedModes holds .id [8 x nSel] = [f_n (Hz);
%                    zeta (-); mode shape (6 rows)] and .order [1 x nSel],
%                    the model order of each selected pole
%   tracked        : struct array [4 x 5] (excitation x noise condition),
%                    output of modal_noise_tracking.m; tracked(s, q)
%                    .<method>(k) holds .found, .freq_err_pct and
%                    .damp_err_pct (signed, %) and .MAC (-) of reference
%                    mode k. Pass [] to check the selection only.
%   published      : structure loaded from data/published_selection.mat;
%                    published.selection(s).<method> holds .id and .order
%                    as in stability
%   publishedNoise : structure loaded from data/published_noise_tracking.mat;
%                    publishedNoise.matrices(s).<method> holds .fn, .zeta
%                    (signed relative errors, %) and .mac (-), each
%                    [6 x 4] (modes x SNR levels), NaN where a mode is not
%                    recovered
%   meta           : structure, fields:
%       .signalNames - cell [1 x 4], excitation names
%       .snrLabels   - cell [1 x 5], noise conditions ('NoNoise' is the
%                      noise-free one)
%
%   OUTPUT
%   ------
%   ok : logical scalar, true when the selection (and, if checked, the
%        noise tracking) matches the paper; the outcome is also printed
%        to the Command Window. No file is written.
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

fields = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'iLF_Standard', 'iLF_Complex'};
tol = 1e-8;
okSel = true; okNoise = true;

fprintf('\nCheck against the paper\n');
for s = 1:numel(meta.signalNames)
    for m = 1:numel(fields)
        a = stability(s).(fields{m}).selectedModes;
        b = published.selection(s).(fields{m});
        same = isequal(size(a.id), size(b.id)) && isequal(a.order, b.order) && ...
            max(abs(a.id(:) - b.id(:)) ./ max(abs(b.id(:)), 1)) < tol;
        if ~same
            okSel = false;
            fprintf('  selection differs: %s / %s (%d poles selected, %d in the paper)\n', ...
                meta.signalNames{s}, fields{m}, numel(a.order), numel(b.order));
        end
    end
end
if okSel, fprintf('  noise-free selection: identical to the paper (24 diagrams)\n'); end

if isempty(tracked)
    ok = okSel; return;
end
noiseIdx = find(~strcmp(meta.snrLabels, 'NoNoise'));
for s = 1:numel(meta.signalNames)
    for m = 1:numel(fields)
        ref = publishedNoise.matrices(s).(fields{m});
        got = nan(size(ref.fn));
        gz = got; gm = got;
        for qi = 1:numel(noiseIdx)
            trk = tracked(s, noiseIdx(qi)).(fields{m});
            for k = 1:numel(trk)
                if trk(k).found
                    got(k, qi) = trk(k).freq_err_pct; gz(k, qi) = trk(k).damp_err_pct; gm(k, qi) = trk(k).MAC;
                end
            end
        end
        cmp = @(x, y) isequal(isnan(x), isnan(y)) && all(abs(x(~isnan(x)) - y(~isnan(y))) < tol * 100);
        if ~(cmp(got, ref.fn) && cmp(gz, ref.zeta) && cmp(gm, ref.mac))
            okNoise = false;
            fprintf('  noise tracking differs: %s / %s\n', meta.signalNames{s}, fields{m});
        end
    end
end
if okNoise, fprintf('  noise tracking vs analytical modes: identical to the paper (4 x 6 x 4 SNR)\n'); end
ok = okSel && okNoise;
end
