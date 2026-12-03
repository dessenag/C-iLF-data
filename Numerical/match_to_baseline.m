function [fMatched, zMatched, macMatched, isSpurious, phiMatched] = match_to_baseline(fEst, zEst, phiEst, fn_true, zeta_true, Phi_true)
% MATCH_TO_BASELINE  Optimal assignment of identified modes to the baseline modes.
%
%   [fMatched, zMatched, macMatched, isSpurious, phiMatched] = ...
%       match_to_baseline(fEst, zEst, phiEst, fn_true, zeta_true, Phi_true)
%
%   Assigns the identified modes to the true baseline modes with a single
%   cost that combines frequency proximity and mode-shape MAC, solved with
%   MATLAB's matchpairs (Hungarian-type optimal bipartite assignment) in
%   place of a greedy nearest-frequency search. Called by
%   plot_stabilised_modeshapes_all.m (Figure 3 of [1]) and
%   plot_stabilised_comparison_all.m (Figures 4, 6, 7 and 8 of [1]) to
%   match each method's noise-free selection to the analytical 6-DoF modes.
%
%   A greedy nearest-frequency match processes the true modes in order and
%   takes the closest estimate, with no way to revise an early choice. A
%   spurious or duplicate pole (e.g. an ill-conditioned eigenvalue of a
%   minimum-order Loewner-type realisation) close in frequency to one true
%   mode, but with near-zero MAC, can then take that mode's assignment, and
%   the error propagates to the other true modes whose estimates are
%   already used. The global assignment over a cost that penalises both
%   frequency error and low MAC avoids this: a candidate close in frequency
%   but with the wrong shape is expensive, so a true mode without an
%   acceptable candidate is left unmatched (NaN) instead of being forced
%   onto the least-bad remaining estimate, and the other modes are not
%   displaced.
%
%   INPUT
%   -----
%   fEst      : real vector [nEst], identified natural frequencies (Hz)
%   zEst      : real vector [nEst], identified damping ratios (-)
%   phiEst    : matrix [P x nEst], identified mode shapes, one per column
%   fn_true   : real vector [nTrue], baseline natural frequencies (Hz)
%   zeta_true : real vector [nTrue], baseline damping ratios (-); accepted
%               but not used by the matching
%   Phi_true  : real matrix [P x nTrue], baseline mode shapes, one per column
%
%   OUTPUT
%   ------
%   fMatched   : real vector [nTrue x 1], matched natural frequency (Hz),
%                NaN where no acceptable match exists
%   zMatched   : real vector [nTrue x 1], matched damping ratio (-), NaN
%                where no acceptable match exists
%   macMatched : real vector [nTrue x 1], MAC (-) between the matched and
%                the true mode shape, NaN where no acceptable match exists
%   isSpurious : logical vector [nTrue x 1], true where the true mode was
%                left unmatched
%   phiMatched : matrix [P x nTrue], matched mode shape, NaN column where
%                unmatched
%
%   DEPENDENCIES: none (matchpairs is part of MATLAB)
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
fMatched = nan(nTrue, 1); zMatched = nan(nTrue, 1); macMatched = nan(nTrue, 1);
isSpurious = true(nTrue, 1);
phiMatched = nan(size(Phi_true, 1), nTrue);
if isempty(fEst)
    return;
end
nEst = numel(fEst);

freqErrFrac = zeros(nTrue, nEst);
macMat      = zeros(nTrue, nEst);
for i = 1:nTrue
    for j = 1:nEst
        freqErrFrac(i, j) = min(abs(fEst(j) - fn_true(i)) / fn_true(i), 1);
        v1 = phiEst(:, j); v2 = Phi_true(:, i);
        macMat(i, j) = abs(v1' * v2)^2 / max((v1' * v1) * (v2' * v2), eps);
    end
end

% Combined cost: 0 = perfect match (exact frequency, MAC = 1), 1 = worst
% possible on both axes. Frequency error and mode-shape mismatch carry
% equal weight.
cost = 0.5 * freqErrFrac + 0.5 * (1 - macMat);

% A degenerate identified mode (e.g. a rank-deficient fit producing a
% NaN/Inf mode-shape column) yields a NaN/Inf entry here; matchpairs
% cannot accept that, so treat it as maximally bad (cost 1, i.e. as
% unmatchable as a candidate can be) rather than letting it error out.
cost(~isfinite(cost)) = 1;

% Reject weak matches: unmatchedCost = 0.35 corresponds roughly to a 20 %
% frequency error together with MAC = 0.6 (or a better value on one axis
% offsetting a worse one), which is above the cost of a correct but
% imperfect match and below that of an unrelated or spurious pole.
unmatchedCost = 0.35;
M = matchpairs(cost, unmatchedCost);

for r = 1:size(M, 1)
    i = M(r, 1); j = M(r, 2);
    fMatched(i)   = fEst(j);
    zMatched(i)   = zEst(j);
    macMatched(i) = macMat(i, j);
    isSpurious(i) = false;
    phiMatched(:, i) = phiEst(:, j);
end
end
