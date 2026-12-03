function trackResult = track_modes_vs_baseline(sysIDReduced, fn_true, zeta_true, Phi_true, freqTolPct, macMin)
% TRACK_MODES_VS_BASELINE  Baseline-guided tracking of stable poles.
%
%   trackResult = track_modes_vs_baseline(sysIDReduced, fn_true, ...
%                     zeta_true, Phi_true, freqTolPct, macMin)
%
%   Automated, baseline-guided modal tracking against an already
%   stability-filtered pole set, used for the noise study of [1]
%   (Section 3.3, Figures 9-20). Called by modal_noise_tracking.m with
%   freqTolPct = 5 and macMin = 0.8, once per excitation, method and noisy
%   condition; the reference modes are the analytical baseline or, with
%   reference = 'own', each method's noise-free selection.
%
%   sysIDReduced is the first output of stabilisation_diagram.m called
%   with plotOption = 'off'. That call runs the order-to-order consistency
%   check (frequency change <= stabParams.dfr, damping change <=
%   stabParams.dz, MAC >= stabParams.dMAC between consecutive orders, plus
%   the global repeated-detection check) without creating figures or
%   opening the pole picker, since Sections 1-4 of that function run
%   before the plotting switch. Only poles that pass the check survive
%   into sysIDReduced, which plays the role of a mode-tracking MAC check
%   (MTMAC); it is therefore not repeated here.
%
%   For each of the nTrue baseline modes, this function scans sysIDReduced
%   from the highest model order downward for a stable pole within
%   freqTolPct of the true frequency and with MAC (against the true mode
%   shape) >= macMin. The first match, i.e. the one at the highest order,
%   is taken as the tracked estimate of that mode; among several
%   candidates at that order, the one with the highest MAC is taken. If no
%   order gives an acceptable match, the mode is reported as not
%   identified, and the search continues independently with the next mode.
%
%   INPUT
%   -----
%   sysIDReduced : struct array, stability-filtered poles per order,
%                  fields .order and .ident = [f (Hz); zeta (-); mode
%                  shape (P rows)], one column per pole; may be empty
%   fn_true      : real vector [1 x nTrue] or [nTrue x 1], true baseline
%                  natural frequencies, Hz
%   zeta_true    : real vector [nTrue], true baseline damping ratios, -
%   Phi_true     : matrix [P x nTrue], true baseline mode shapes
%                  (P = number of output channels, 6 here)
%   freqTolPct   : scalar, maximum relative frequency error accepted, in %
%   macMin       : scalar in [0, 1], minimum MAC against the true mode
%                  shape accepted
%
%   OUTPUT
%   ------
%   trackResult : struct array [1 x nTrue], fields:
%       .found        - logical, true if the mode was tracked
%       .order        - model order at which it was found
%       .freq_est     - identified natural frequency, Hz
%       .zeta_est     - identified damping ratio, -
%       .MAC          - MAC against the true mode shape, -
%       .freq_err_pct - signed frequency error against the baseline,
%                       100 (f_est - f_true)/f_true, %
%       .damp_err_pct - signed damping error against the baseline,
%                       100 (zeta_est - zeta_true)/zeta_true, %
%       All fields except .found are NaN when the mode is not found.
%
%   DEPENDENCIES: none (its input comes from C-iLF/stabilisation_diagram.m)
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

nTrue = numel(fn_true);
trackResult = repmat(struct('found', false, 'order', NaN, 'freq_est', NaN, ...
    'zeta_est', NaN, 'MAC', NaN, 'freq_err_pct', NaN, 'damp_err_pct', NaN), 1, nTrue);

if isempty(sysIDReduced)
    return;
end
ordersAll = sort(unique([sysIDReduced.order]), 'descend');

for i = 1:nTrue
    for oi = 1:numel(ordersAll)
        ord = ordersAll(oi);
        entry = sysIDReduced([sysIDReduced.order] == ord);
        if isempty(entry) || isempty(entry.ident) || size(entry.ident, 2) == 0
            continue;
        end
        fEst   = entry.ident(1, :);
        zEst   = entry.ident(2, :);
        phiEst = entry.ident(3:end, :);

        freqErrFrac = abs(fEst - fn_true(i)) / fn_true(i);
        candIdx = find(freqErrFrac <= freqTolPct / 100);
        if isempty(candIdx)
            continue;
        end

        macVals = nan(1, numel(candIdx));
        for cj = 1:numel(candIdx)
            v1 = phiEst(:, candIdx(cj)); v2 = Phi_true(:, i);
            macVals(cj) = abs(v1' * v2)^2 / max((v1' * v1) * (v2' * v2), eps);
        end
        [bestMAC, bj] = max(macVals);
        if bestMAC < macMin
            continue;
        end
        bestIdx = candIdx(bj);

        trackResult(i).found        = true;
        trackResult(i).order        = ord;
        trackResult(i).freq_est     = fEst(bestIdx);
        trackResult(i).zeta_est     = zEst(bestIdx);
        trackResult(i).MAC          = bestMAC;
        trackResult(i).freq_err_pct = 100 * (fEst(bestIdx) - fn_true(i)) / fn_true(i);
        trackResult(i).damp_err_pct = 100 * (zEst(bestIdx) - zeta_true(i)) / zeta_true(i);
        break;
    end
end
end
