function [id, model, fit] = iLF(FRF, freq, options)
% ILF  Improved Loewner Framework for modal analysis of FRFs.
%
%   id = iLF(FRF, freq, options)
%   [id, model] = iLF(FRF, freq, options)
%   [id, model, fit] = iLF(FRF, freq, options)
%
%   Identifies natural frequencies, damping ratios and mode shapes from
%   SISO, SIMO or MIMO frequency response functions with the improved
%   Loewner Framework (iLF), in its complex-valued form (C-iLF, default)
%   or in its standard real-valued form. The frequency lines are split
%   into a left set (odd lines) and a right set (even lines). SIMO and
%   MIMO data are projected on random tangential directions drawn with
%   randn; for SISO data the scalar Loewner matrices are built directly.
%   The Loewner matrix is decomposed once by SVD and projected to every
%   requested model order. Poles with positive real part are reflected
%   into the left half-plane, and one mode is returned per finite pole
%   with positive imaginary part: the positive-frequency data constrain
%   these poles only, and in the complex partition a pole may have no
%   conjugate partner, so no pairing is attempted. Called by
%   tutorial_plain.m; the first output is the input of
%   Utilities/stabilisation_diagram.m.
%
%   Example:
%     opts = struct('order', 12:2:80, 'partition', 'complex', 'seed', 42);
%     id = iLF(FRF, freq, opts);          % C-iLF
%     opts.partition = 'real';
%     idStd = iLF(FRF, freq, opts);       % standard iLF, same directions
%
%   INPUT
%   -----
%   FRF     : complex array, frequency response functions, in the unit of
%             the measured data (P outputs, M inputs, N frequency lines):
%               MIMO: [P x M x N] array
%               SIMO: [P x N] or [N x P] matrix (the longer dimension is
%                     taken as frequency), or [P x 1 x N] array
%               SISO: vector of length N, or [1 x 1 x N] array
%   freq    : real vector [N x 1] or [1 x N], frequency lines in Hz or
%             rad/s; natural frequencies and poles are returned in the
%             same unit. Purely imaginary values s = i*omega are also
%             accepted.
%   options : structure (only .order is required; any other field name
%             raises an error), fields:
%       .order         - model order(s), positive integer scalar or
%                        vector, e.g. 12:2:80; an order larger than the
%                        Loewner matrix is reduced to its size  (required)
%       .partition     - 'complex': C-iLF, the measured samples are
%                        interpolated as they are and the Loewner
%                        matrices are complex, [ceil(N/2) x floor(N/2)];
%                        'real': standard iLF, every sample is paired with
%                        its complex conjugate and the pencil is mapped to
%                        real entries, twice that size in each
%                        dimension                         (def: 'complex')
%       .seed          - [] uses the current random generator for the
%                        tangential directions (SIMO/MIMO data); an
%                        integer seeds it, rng(seed, 'twister'), for this
%                        call only, and the previous generator state is
%                        restored on exit                        (def: [])
%       .complexShapes - true adds id.phi_complex and id.phi_raw
%                                                             (def: false)
%       .poles         - true adds id.poles                   (def: false)
%       .participation - true adds id.L                       (def: false)
%
%   OUTPUT
%   ------
%   id    : structure array [1 x numel(options.order)], one element per
%           model order, in ascending order of the model order, fields:
%       .order       - model order used, integer scalar
%       .ident       - real matrix [(2+P) x n_modes], [f_n; zeta; phi]:
%                      natural frequencies in the unit of freq, damping
%                      ratios [-] and real-valued mode shapes (unit
%                      maximum amplitude, each component signed by the
%                      cosine of its phase relative to output 1)
%       .phi_complex - complex matrix [P x n_modes], complex mode shapes
%                      (with .complexShapes)
%       .phi_raw     - real matrix [P x n_modes], moduli of phi_complex
%                      (with .complexShapes)
%       .poles       - complex vector [n_modes x 1], retained poles, all
%                      with positive imaginary part, in the unit of freq
%                      (with .poles)
%       .L           - complex matrix [M x n_modes], modal participation
%                      factors (with .participation)
%   model : structure array, same size as id, identified model of order k
%           (second output), fields:
%       .A, .E       - [k x k] matrices; .B [k x M]; .C [P x k]; .D = 0.
%                      Descriptor state space H(s) = C*(s*E - A)^(-1)*B
%                      in the projected Loewner basis; when unstable
%                      poles are reflected, A is diagonal, E = I and B, C
%                      are in the eigenvector basis
%       .C_modal, .B_modal, .Lambda - [P x n_modes], [n_modes x M] and
%                      diagonal [n_modes x n_modes]: modal form
%                      H(s) = C_modal*(s*I - Lambda)^(-1)*B_modal, one
%                      mode per column of id.ident, in the same order
%       .C_modal_full, .B_modal_full, .Lambda_full - [P x k], [k x M]
%                      and diagonal [k x k]: modal form with all k
%                      eigenvalues (physical and computational), sorted
%                      by frequency
%   fit   : structure array, same size as id (third output; computed only
%           when requested, as it is the most expensive step), field:
%       .FRF_fit     - complex array [P x M x N], FRF of the identified
%                      model, in the unit of FRF
%
%   DEPENDENCIES: none (base MATLAB only)
%
%   LICENCE: GNU General Public License v3.0 (GPL 3.0) (see LICENSE)
%
%   AUTHOR(S): G. Dessena
%              Department of Aerospace Engineering, Universidad Carlos III de Madrid
%              gdessena@ing.uc3m.es
%
%   REFERENCES:
%     [1] G. Dessena, M. Civera, and A. Marcos, "Complex-valued data
%         partitioning for experimental modal analysis with the Loewner
%         Framework," arXiv:2612.02349, 2026. Preprint.
%     [2] G. Dessena and M. Civera, "Improved tangential
%         interpolation-based multi-input multi-output modal analysis of
%         a full aircraft," European Journal of Mechanics - A/Solids,
%         vol. 110, p. 105495, 2025,
%         doi: 10.1016/j.euromechsol.2024.105495.
%     [3] G. Dessena, M. Civera, L. Zanotti Fragonara, D. I. Ignatyev, and
%         J. F. Whidborne, "A Loewner-based system identification and
%         structural health monitoring approach for mechanical systems,"
%         Structural Control and Health Monitoring, vol. 2023, 2023,
%         doi: 10.1155/2023/1891062.
%     [4] G. Dessena, "A tutorial for the improved Loewner Framework for
%         modal analysis," Software, Universidad Carlos III de Madrid,
%         2024, doi: 10.5281/zenodo.13863292.
%     [5] A. J. Mayo and A. C. Antoulas, "A framework for the solution of
%         the generalized realization problem," Linear Algebra and its
%         Applications, vol. 425, pp. 634-662, 2007,
%         doi: 10.1016/j.laa.2007.03.008.
%     [6] A. C. Antoulas, Loewner framework tutorial, Elgersburg, 2014.
% =========================================================================

%% Options
if nargin < 3 || ~isstruct(options) || ~isfield(options, 'order') || isempty(options.order)
    error('iLF:noOrder', 'options.order (model order or vector of orders) is required.');
end
defaults = struct('partition', 'complex', 'seed', [], 'complexShapes', false, ...
                  'poles', false, 'participation', false);
fn = fieldnames(defaults);
for i = 1:numel(fn)
    if ~isfield(options, fn{i}) || isempty(options.(fn{i}))
        options.(fn{i}) = defaults.(fn{i});
    end
end
known = [{'order'}; fn];
unknown = setdiff(fieldnames(options), known);
if ~isempty(unknown)
    error('iLF:unknownOption', 'Unknown option(s): %s. Valid options: %s.', ...
        strjoin(unknown, ', '), strjoin(known, ', '));
end
partition_mode = lower(char(options.partition));
if ~any(strcmp(partition_mode, {'complex', 'real'}))
    error('iLF:badPartition', 'options.partition must be ''complex'' or ''real''.');
end
nn = options.order;
si = freq;
wantFit = nargout >= 3;

%% Verify and orient FRF dimensions
sizeF = size(FRF);
ndimF = length(sizeF);

if ndimF == 3
    P = sizeF(1);  M = sizeF(2);  NF = sizeF(3);
    Hi = FRF;
elseif ndimF == 2
    if min(sizeF) == 1
        % SISO: vector
        FRF = FRF(:);
        P = 1; M = 1; NF = length(FRF);
        Hi = reshape(FRF, [1, 1, NF]);
    else
        % P x N or N x P matrix (SIMO)
        if sizeF(1) > sizeF(2)
            FRF = FRF.';
        end
        P = size(FRF, 1); M = 1; NF = size(FRF, 2);
        Hi = reshape(FRF, [P, 1, NF]);
    end
else
    error('iLF:BadFRF', 'FRF must be a vector, 2-D, or 3-D array.');
end

is_siso = (P == 1 && M == 1);

% Orient si as column, ensure imaginary
si = si(:);
N = length(si);
if N ~= NF
    error('iLF:SizeMismatch', ...
        'Length of freq (%d) must match the FRF frequency dimension (%d).', N, NF);
end
if all(imag(si) == 0)
    si = si .* 1j;
end

%% ================================================================
%  LOEWNER MATRIX CONSTRUCTION
% =================================================================

% Partition: odd indices -> left (mu, V), even indices -> right (la, W)
idx1 = 1:2:N;
idx2 = 2:2:N;
mu = si(idx1);
la = si(idx2);

if is_siso
    % --- SISO: direct scalar Loewner (Antoulas, no tangential dirs) ---
    V_scalar = zeros(length(mu), 1);
    W_scalar = zeros(1, length(la));
    for i = 1:length(mu)
        V_scalar(i) = Hi(1, 1, idx1(i));
    end
    for j = 1:length(la)
        W_scalar(j) = Hi(1, 1, idx2(j));
    end

    den = mu * ones(1, length(la)) - ones(length(mu), 1) * la.';
    LL  = (V_scalar * ones(1, length(la)) - ones(length(mu), 1) * W_scalar) ./ den;
    sLL = (diag(mu) * V_scalar * ones(1, length(la)) - ...
           ones(length(mu), 1) * W_scalar .* (ones(length(mu), 1) * la.')) ./ den;

    V_out = V_scalar;
    W_out = W_scalar;
else
    % --- SIMO/MIMO: tangential interpolation with random directions ---
    if ~isempty(options.seed)
        rngPrev = rng;
        rng(options.seed, 'twister');
    end
    L = randn(length(mu), P);
    R = randn(M, length(la));
    if ~isempty(options.seed)
        rng(rngPrev);
    end
    V_tang = zeros(length(mu), M);
    W_tang = zeros(P, length(la));
    for i = 1:length(mu)
        V_tang(i, :) = L(i, :) * Hi(:, :, idx1(i));
    end
    for j = 1:length(la)
        W_tang(:, j) = Hi(:, :, idx2(j)) * R(:, j);
    end

    den = mu * ones(1, length(la)) - ones(length(mu), 1) * la.';
    LL  = (V_tang * R - L * W_tang) ./ den;
    sLL = (diag(mu) * V_tang * R - L * W_tang * diag(la)) ./ den;

    V_out = V_tang;
    W_out = W_tang;
end

%% Conjugate append + coordinate transform (standard iLF only)
if strcmpi(partition_mode, 'real')
    % LEFT subset
    idxRe_mu = (imag(mu) == 0);
    muRe = mu(idxRe_mu);
    muIm = [];
    if sum(idxRe_mu) ~= length(mu)
        idxIm_mu = (imag(mu) ~= 0);
        nIm = sum(idxIm_mu);
        muIm = zeros(2 * nIm, 1);
        muIm(1:2:end) = mu(idxIm_mu);
        muIm(2:2:end) = conj(mu(idxIm_mu));

        VIm_tmp = zeros(2 * nIm, size(V_out, 2));
        VIm_tmp(1:2:end, :) = V_out(idxIm_mu, :);
        VIm_tmp(2:2:end, :) = conj(V_out(idxIm_mu, :));

        mu = [muRe; muIm];
        V_out = [V_out(idxRe_mu, :); VIm_tmp];

        if ~is_siso
            LIm = zeros(2 * nIm, P);
            LIm(1:2:end, :) = L(idxIm_mu, :);
            LIm(2:2:end, :) = conj(L(idxIm_mu, :));
            L = [L(idxRe_mu, :); LIm];
        end
    end

    % RIGHT subset
    idxRe_la = (imag(la) == 0);
    laRe = la(idxRe_la);
    laIm = [];
    if sum(idxRe_la) ~= length(la)
        idxIm_la = (imag(la) ~= 0);
        nIm_la = sum(idxIm_la);
        laIm = zeros(2 * nIm_la, 1);
        laIm(1:2:end) = la(idxIm_la);
        laIm(2:2:end) = conj(la(idxIm_la));

        WIm_tmp = zeros(size(W_out, 1), 2 * nIm_la);
        WIm_tmp(:, 1:2:end) = W_out(:, idxIm_la);
        WIm_tmp(:, 2:2:end) = conj(W_out(:, idxIm_la));

        la = [laRe; laIm];
        W_out = [W_out(:, idxRe_la), WIm_tmp];

        if ~is_siso
            RIm = zeros(M, 2 * nIm_la);
            RIm(:, 1:2:end) = R(:, idxIm_la);
            RIm(:, 2:2:end) = conj(R(:, idxIm_la));
            R = [R(:, idxRe_la), RIm];
        end
    end

    % Recompute Loewner with appended data
    eNL = ones(length(mu), 1);
    eNR = ones(length(la), 1);
    den = mu * eNR.' - eNL * la.';
    if is_siso
        LL  = (V_out * eNR.' - eNL * W_out) ./ den;
        sLL = ((mu .* V_out) * eNR.' - eNL * (W_out .* la.')) ./ den;
    else
        LL  = (V_out * R - L * W_out) ./ den;
        sLL = (diag(mu) * V_out * R - L * W_out * diag(la)) ./ den;
    end

    % Coordinate transformation to real
    nMuRe = length(muRe);
    nLaRe = length(laRe);
    nPairsMu = length(muIm) / 2;
    nPairsLa = length(laIm) / 2;

    TL = eye(nMuRe + 2 * nPairsMu);
    TR = eye(nLaRe + 2 * nPairsLa);
    blockTL = (1 / sqrt(2)) * [1, 1; -1j, 1j];
    blockTR = (1 / sqrt(2)) * [1, 1j; 1, -1j];

    if nPairsMu > 0
        idxBlk = nMuRe + 1 : nMuRe + 2 * nPairsMu;
        TL(idxBlk, idxBlk) = kron(eye(nPairsMu), blockTL);
    end
    if nPairsLa > 0
        idxBlk = nLaRe + 1 : nLaRe + 2 * nPairsLa;
        TR(idxBlk, idxBlk) = kron(eye(nPairsLa), blockTR);
    end

    LL    = real(TL * LL * TR);
    sLL   = real(TL * sLL * TR);
    W_out = real(W_out * TR);
    V_out = real(TL * V_out);
end

%% SVD of the Loewner matrix (computed once)
[Y_svd, ~, X_svd] = svd(LL);

%% Iterate over requested model orders
iter_array = sort(nn, 'descend');
r_iter = 1:length(iter_array);

for ij = r_iter
    k = iter_array(ij);
    k = min(k, min(size(LL)));

    % Project Loewner matrices to order k
    Yk = Y_svd(:, 1:k);
    Xk = X_svd(:, 1:k);

    % Descriptor state-space: H(s) = C*(sE - A)\B
    E = Yk' * LL * Xk;
    A = Yk' * sLL * Xk;
    B = Yk' * V_out;
    C = -W_out * Xk;

    % Stabilise unstable poles
    [Z, ew] = eig(A, E);
    idx_unstable = real(diag(ew)) > 0;
    if any(idx_unstable)
        A = E \ A;
        B = E \ B;
        E = eye(k);
        [Z, ew] = eig(A);
        idx_unstable = real(diag(ew)) > 0;
        ew(idx_unstable, idx_unstable) = ...
            -real(ew(idx_unstable, idx_unstable)) + ...
            1j * imag(ew(idx_unstable, idx_unstable));
        A = ew;
        B = Z \ B;
        C = C * Z;
    end

    D_mat = 0;
    Am = A; Bm = B; Cm = C; Dm = D_mat; Em = E;

    % Eigendecomposition for modal properties
    Ae = pinv(Em) * Am;
    [Ve, De] = eig(Ae);
    Di = diag(De);

    % Sort by frequency (ascending)
    [w, Id] = sort(abs(Di));
    z = -real(Di(Id)) ./ abs(Di(Id));

    % Modal-form matrices sorted by frequency:
    %   H(s) = C_modal * (sI - Lambda)^{-1} * B_modal
    C_modal_full = Cm * Ve(:, Id);       % P x k
    B_modal_full = Ve \ (pinv(Em) * Bm); % E^-1 belongs to the modal form
    B_modal_full = B_modal_full(Id, :);  % k x M
    Lambda_full  = diag(Di(Id));         % k x k diagonal

    % Mode shapes (output matrix columns)
    PHI_complex_full = C_modal_full;

    % Real-valued mode shapes: unit maximum, sign from the phase relative
    % to output 1
    mod_val = abs(PHI_complex_full);
    mod_val = mod_val ./ max(mod_val, [], 1);
    ph = angle(PHI_complex_full);
    ph1 = ph - ph(1, :);

    % Assemble full result
    DUMMY = [w.'; z.'; mod_val .* sign(cos(ph1))];

    % One mode per retained pole: the finite poles with positive imaginary
    % part. The positive-frequency data constrain these poles only. In the
    % real partition each of them has an exact conjugate partner; in the
    % complex partition it may have none, so no pairing is attempted.
    lam = Di(Id);
    idx_pair = find(isfinite(lam) & imag(lam) > 0).';

    % --- Store results ---
    idx_store = sort(r_iter, 'descend');
    ii = idx_store(ij);

    id(ii).order = k;
    id(ii).ident = DUMMY(:, idx_pair);
    if options.complexShapes
        id(ii).phi_complex = PHI_complex_full(:, idx_pair);
        id(ii).phi_raw     = abs(PHI_complex_full(:, idx_pair));
    end
    if options.poles
        id(ii).poles = Di(Id(idx_pair));
    end
    if options.participation
        id(ii).L = B_modal_full(idx_pair, :).';  % M x n_modes
    end

    if nargout >= 2
        % Descriptor state-space matrices (Loewner projected basis)
        model(ii).A = Am;
        model(ii).B = Bm;
        model(ii).C = Cm;
        model(ii).D = Dm;
        model(ii).E = Em;
        % Modal form: all k eigenvalues (sorted by frequency) ...
        model(ii).C_modal_full = C_modal_full;
        model(ii).B_modal_full = B_modal_full;
        model(ii).Lambda_full  = Lambda_full;
        % ... and one per identified mode (same column order as id.ident)
        model(ii).C_modal = C_modal_full(:, idx_pair);
        model(ii).B_modal = B_modal_full(idx_pair, :);
        model(ii).Lambda  = Lambda_full(idx_pair, idx_pair);
    end

    if wantFit
        % Fitted FRF
        FRF_fit = zeros(P, M, N);
        for iij = 1:N
            FRF_fit(:, :, iij) = Cm * ((si(iij) .* Em - Am) \ Bm);
        end
        fit(ii).FRF_fit = FRF_fit;
    end
end

end
