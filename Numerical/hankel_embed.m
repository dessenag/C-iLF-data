function Yembed = hankel_embed(Y, d)
% HANKEL_EMBED  Stack time-shifted copies of a multichannel signal.
%
%   Yembed = hankel_embed(Y, d)
%
%   Stacks d time-shifted copies of a P-channel signal into a (d*P) x
%   (N-d+1) Hankel-embedded matrix. This raises the achievable state-space
%   order of rank-limited output-only methods: DMD_id doubles the row count
%   it receives through its own time-shift augmentation, so P channels
%   alone would cap its order at 2*P and any higher requested order would
%   be reduced to that value. Called by modal_identification.m and
%   modal_timing.m on the IRF before DMD_id, for the DMD results of the
%   numerical case study (Section 3 of [1]) and the timing of Table 2.
%
%   INPUT
%   -----
%   Y : real matrix [P x N], P channels by N samples (in the benchmark the
%       IRF, [6 x 4096]); any unit, passed through unchanged
%   d : positive integer, number of delay-embedded copies to stack (d <= N)
%
%   OUTPUT
%   ------
%   Yembed : real matrix [(d*P) x (N-d+1)], same unit as Y; rows
%            (k-1)*P+1 to k*P hold Y(:, k:k+N-d), for k = 1, ..., d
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

[P, N] = size(Y);
Ncols = N - d + 1;
Yembed = zeros(d * P, Ncols);
for k = 1:d
    Yembed((k - 1) * P + 1:k * P, :) = Y(:, k:k + Ncols - 1);
end
end
