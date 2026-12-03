function [id, model, fit] = pLSCF_id(FRF, si, nn, varargin)
% PLSCF_ID  Poly-reference LSCF (p-LSCF) modal identification from FRFs.
%
%   [id, model, fit] = pLSCF_id(FRF, si, nn)
%   [id, model, fit] = pLSCF_id(FRF, si, nn, 'DataType', dtype)
%
%   Poly-reference Least-Squares Complex Frequency-domain (p-LSCF) modal
%   parameter estimation of SISO, SIMO and MIMO FRF or spectral data
%   [2], [3]. The method identifies a right matrix-fraction model
%   H(w) = B(w)*A(w)^-1 on a z-domain polynomial basis, with z-domain
%   sampling interval Ts = 1/(2*f_max) (f_max the highest frequency line).
%   At each polynomial order p:
%     Step 1: the reduced normal equations, with the constraint
%             alpha_0 = I [4], give the denominator coefficients; poles
%             and participation factors follow from the eigendecomposition
%             of the companion matrix. Only stable poles (Re < 0, Im > 0)
%             are kept.
%     Step 2: least-squares frequency-domain (LSFD) fitting of the
%             pole-residue model (local functions lsfd_2q, with lower
%             and upper residual terms, and lsfd_4q) gives the mode
%             shapes for the given poles and participation factors.
%   No stabilisation diagram logic is included; poles are compared across
%   orders and physical modes selected with stabilisation_diagram.m. The
%   p-LSCF method is described commercially under the trademarked name
%   PolyMAX (Siemens/LMS International); this implementation is
%   independent of that product and uses the p-LSCF designation for the
%   published mathematical formulation. The FRF dimension handling and
%   the output format follow iLF.m. Called by modal_identification.m and
%   modal_timing.m.
%
%   INPUT
%   -----
%   FRF : complex array [P x M x N] (outputs x inputs x frequency lines),
%         FRF or spectral data; a vector of length N or a [1 x 1 x N]
%         array for SISO; a [P x N] or [N x P] matrix for SIMO (the
%         shorter dimension is taken as outputs). Unit of the data (e.g.
%         accelerance); the function does not depend on it.
%   si  : vector [N x 1] or [1 x N], frequency lines in Hz, real or as
%         j*f; real values are multiplied by j internally
%   nn  : positive integer scalar or vector, polynomial model order(s) p;
%         a p-th order model with M references yields p*M poles
%   Name-Value options:
%       'DataType' - 'EMA': 2-quadrant pole-residue model, for FRF or
%                    positive power spectra (PSD+, which have 2-quadrant
%                    symmetry); 'OMA': 4-quadrant pole-residue model, for
%                    raw PSD data                        (def: 'EMA')
%
%   OUTPUT
%   ------
%   id    : struct array [1 x numel(nn)], one element per order, in
%           ascending order of nn, fields:
%       .ident       - real matrix [(2 + P) x n_modes]: natural
%                      frequencies in Hz; damping ratios [-]; mode shapes
%                      normalised to unit maximum magnitude, real with
%                      sign from the phase relative to output 1
%       .order       - integer, polynomial model order p used
%       .poles       - complex matrix [n_modes x 2], conjugate pole pairs
%                      in Hz (s = j*f convention); column 1 the pole with
%                      Im > 0, column 2 its conjugate
%       .phi_complex - complex matrix [P x n_modes], complex mode shapes,
%                      largest component scaled to 1
%       .phi_raw     - real matrix [P x n_modes], magnitudes of
%                      phi_complex
%       .L           - complex matrix [M x n_modes], modal participation
%                      factors
%   model : struct array [1 x numel(nn)], same indexing as id, fields
%           (all stable poles, sorted by ascending frequency):
%       .C_modal, .C_modal_full - complex matrix [P x n_modes], modal
%                      output matrix (mode shapes)
%       .B_modal, .B_modal_full - complex matrix [n_modes x M], modal
%                      input matrix (participation factors)
%       .Lambda, .Lambda_full   - complex diagonal matrix
%                      [n_modes x n_modes], poles in Hz
%       .companion   - real matrix [p*M x p*M], companion matrix
%       .alpha       - real array [M x M x (p + 1)], denominator
%                      coefficient matrices
%   fit   : struct array [1 x numel(nn)], same indexing as id, field:
%       .FRF_fit     - complex array [P x M x N], FRF synthesised from the
%                      pole-residue model, same unit as FRF
%
%   DEPENDENCIES: none (local functions lsfd_2q and lsfd_4q)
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
%     [2] B. Peeters, H. Van der Auweraer, P. Guillaume, and J. Leuridan,
%         "The PolyMAX frequency-domain method: a new standard for modal
%         parameter estimation?," Shock and Vibration, vol. 11, no. 3-4,
%         pp. 395-409, 2004.
%     [3] E. Reynders, "System identification methods for (operational)
%         modal analysis: review and comparison," Archives of
%         Computational Methods in Engineering, vol. 19, no. 1,
%         pp. 51-124, 2012.
%     [4] B. Cauberghe, P. Guillaume, P. Verboven, S. Vanlanduit, and
%         E. Parloo, "On the influence of the parameter constraint on the
%         stability of the poles and the discrimination capabilities of
%         the stabilisation diagrams," Mechanical Systems and Signal
%         Processing, vol. 19, no. 5, pp. 989-1014, 2005.
% =========================================================================

%% Parse inputs
ip = inputParser;
addRequired(ip, 'FRF');
addRequired(ip, 'si', @isnumeric);
addRequired(ip, 'nn', @isnumeric);
addParameter(ip, 'DataType', 'EMA', @(x) any(strcmpi(x, {'EMA','OMA'})));
parse(ip, FRF, si, nn, varargin{:});
dtype = upper(ip.Results.DataType);

%% Verify and orient FRF dimensions (same convention as iLF)
sizeF = size(FRF);
ndimF = length(sizeF);

if ndimF == 3
    P = sizeF(1); M = sizeF(2); NF = sizeF(3);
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
    error('pLSCF_id:BadFRF', 'FRF must be a vector, 2-D, or 3-D array.');
end

% Orient si as column, ensure imaginary
si = si(:);
N = length(si);
if N ~= NF
    error('pLSCF_id:SizeMismatch', ...
        'Length of si (%d) must match FRF frequency dimension (%d).', N, NF);
end
if all(imag(si) == 0)
    si = si .* 1j;
end

% Extract frequency in Hz for z-basis computation
freq_hz = imag(si);

%% ================================================================
%  PRE-COMPUTATION: z-basis and Kronecker blocks for max(nn)
% =================================================================

% Sort model orders
nn = sort(nn(:).', 'ascend');
pmax = max(nn);

% z-domain sampling interval [Peeters 2004, Eq. 24]. It must satisfy
% 2*pi*freq_hz(end)*Ts <= pi (Nyquist) because zk below uses the absolute
% frequency, not one rebased to start at 0. Using the span of the band
% (freq_hz(end)-freq_hz(1)) instead of its upper edge would push the top
% frequency points past the Nyquist fold (about 1 % of the points for the
% 1-100 Hz band) and corrupt the polynomial basis there.
Ts = 1 / (2 * freq_hz(end));

% z-variable at each frequency line
%   z_k = exp(j * 2*pi * f_k * Ts)    [Peeters 2004, Eq. 4]
zk = exp(1j * 2 * pi * freq_hz * Ts);

% Vandermonde matrix of z-powers: Z(k,r+1) = zk(k)^r, r = 0,...,pmax
Zpow = zeros(NF, pmax + 1);
Zpow(:, 1) = ones(NF, 1);
for r = 2:pmax+1
    Zpow(:, r) = Zpow(:, r-1) .* zk;
end

% Kronecker-structured blocks per output [Peeters 2004, Eq. 11]
%   For output o, row k: Y_o(k,:) = -kron(Zpow(k,:), H_o(k,:))
%   H_o(k,:) = Hi(o, :, k) which is 1 x M
%   Stored for pmax; lower orders use leading columns.
Ykron = zeros(NF, (pmax + 1) * M, P);
for io = 1:P
    for ik = 1:NF
        ho = Hi(io, :, ik);                           % 1 x M
        Ykron(ik, :, io) = -kron(Zpow(ik, :), ho);
    end
end

%% ================================================================
%  ITERATE OVER MODEL ORDERS
% =================================================================
nOrders = numel(nn);

for ij = 1:nOrders
    pp = nn(ij);
    pp = min(pp, pmax);

    %% ---- Step 1: Denominator identification ----
    %
    % Reduced normal equations [Peeters 2004, Eq. 21]:
    %   M * alpha = 0,   M = sum_o (T_o - S_o^T R^{-1} S_o)
    % where [Peeters 2004, Eq. 17]:
    %   R = Re(X^H X),  S_o = Re(X^H Y_o),  T_o = Re(Y_o^H Y_o)

    Xp = Zpow(:, 1:pp+1);                            % NF x (pp+1)
    Yp = Ykron(:, 1:(pp+1)*M, :);                    % NF x (pp+1)*M x P

    R = real(Xp' * Xp);                              % (pp+1) x (pp+1)

    dim_a = (pp + 1) * M;
    Macc  = zeros(dim_a);

    for io = 1:P
        Yio = Yp(:, :, io);
        So  = real(Xp' * Yio);                       % (pp+1) x dim_a
        To  = real(Yio' * Yio);                       % dim_a x dim_a
        Macc = Macc + To - So' * (R \ So);
    end

    % Constraint alpha_0 = I_M [Cauberghe 2005]
    % Partition: rows/cols 1:M -> constrained; M+1:end -> free
    alpha_free = -Macc(M+1:end, M+1:end) \ Macc(M+1:end, 1:M);
    alpha_full = [eye(M); alpha_free];                % (pp+1)*M x M

    % Unpack denominator coefficient matrices A_r (M x M), r = 0,...,pp
    Acoeff = zeros(M, M, pp + 1);
    for r = 0:pp
        Acoeff(:, :, r+1) = alpha_full(r*M + (1:M), :);
    end

    % Companion matrix [Peeters 2004, Section 2.4]
    %   C = [ -A_pp^{-1} A_{pp-1}  ...  -A_pp^{-1} A_0 ]
    %       [          I_M          ...        0          ]
    Ap_inv = Acoeff(:, :, pp+1) \ eye(M);
    Comp = zeros(pp * M);
    for r = 1:pp
        cols = (r - 1)*M + (1:M);
        Comp(1:M, cols) = -Ap_inv * Acoeff(:, :, pp + 1 - r);
    end
    if pp > 1
        Comp(M+1:end, 1:(pp-1)*M) = eye((pp - 1) * M);
    end

    % Eigendecomposition -> poles (z-domain) and participation factors
    [Veig, Deig] = eig(Comp);
    dz = diag(Deig);

    % Transform to continuous-time [Hz, same convention as iLF]
    lam_hz = log(dz) / (Ts * 2 * pi);

    % Participation factors: first M rows of eigenvectors
    pf_all = Veig(1:M, :);

    % Sort by ascending frequency
    [wAll, Isort] = sort(abs(lam_hz));
    lam_hz = lam_hz(Isort);
    pf_all = pf_all(:, Isort);

    % Stable poles: standard continuous-time convention, Re(lambda) < 0
    % (decaying). At low order the real z-domain eigenvalues of the
    % companion matrix include (a) a non-oscillatory residual pole (positive
    % real part after the log(z)/Ts mapping) and (b) an aliasing artefact
    % from negative real z-eigenvalues: log() of a negative real number
    % lands on the Nyquist-fold frequency 1/(2*Ts) and satisfies Re > 0 and
    % Im > 0. A filter on Re(lambda) > 0 with a sign flip would select that
    % artefact and discard the physical pole; the condition Re(lambda) < 0,
    % without a sign flip, recovers the true mode, as checked on an
    % analytical 2-DoF case.
    idx_stab = real(lam_hz) < 0 & imag(lam_hz) > 0 & lam_hz ~= 0;

    lam_stab = lam_hz(idx_stab);
    pf_stab  = pf_all(:, idx_stab);
    n_stab   = numel(lam_stab);

    %% ---- Step 2: LSFD mode shape estimation ----
    if n_stab > 0
        switch dtype
            case 'EMA'
                [Phi_stab, Hsyn] = lsfd_2q(Hi, si, lam_stab, pf_stab);
            case 'OMA'
                [Phi_stab, Hsyn] = lsfd_4q(Hi, si, lam_stab, pf_stab);
        end
    else
        Phi_stab = zeros(P, 0);
        Hsyn = zeros(P, M, NF);
    end

    %% ---- Assemble outputs (same convention as iLF) ----

    % Modal frequencies and damping from stable poles
    fn_stab = abs(lam_stab);                          % Hz
    dr_stab = -real(lam_stab) ./ abs(lam_stab);       % [-]

    % Modal-form matrices (all stable poles)
    C_modal_full = Phi_stab;                          % P x n_stab
    B_modal_full = pf_stab.';                         % n_stab x M
    Lambda_full  = diag(lam_stab);                    % n_stab x n_stab

    % Normalise mode shapes for ident output
    if n_stab > 0
        mod_val = abs(Phi_stab);
        mod_val = mod_val ./ max(mod_val, [], 1);
        ph = angle(Phi_stab);
        ph1 = ph - ph(1, :);
        phi_norm = mod_val .* sign(cos(ph1));
    else
        phi_norm = zeros(P, 0);
    end

    ident_out = [fn_stab.'; dr_stab.'; phi_norm];

    % Poles as n_modes x 2 (conjugate pairs)
    poles_out = [lam_stab, conj(lam_stab)];

    % --- id struct ---
    id(ij).ident       = ident_out;
    id(ij).order       = pp;
    id(ij).poles       = poles_out;
    id(ij).phi_complex = Phi_stab;
    id(ij).phi_raw     = abs(Phi_stab);
    id(ij).L           = pf_stab;                     % M x n_stab

    % --- model struct ---
    model(ij).C_modal_full = C_modal_full;
    model(ij).B_modal_full = B_modal_full;
    model(ij).Lambda_full  = Lambda_full;

    model(ij).C_modal = C_modal_full;                 % same (all are stable)
    model(ij).B_modal = B_modal_full;
    model(ij).Lambda  = Lambda_full;

    model(ij).companion = Comp;
    model(ij).alpha     = Acoeff;

    % --- fit struct ---
    % Synthesise FRF from pole-residue model
    %   H(s) = C_modal * (s*I - Lambda)^{-1} * B_modal
    if n_stab > 0
        fit(ij).FRF_fit = Hsyn;
    else
        fit(ij).FRF_fit = zeros(P, M, NF);
    end
end

end


% =========================================================================
%  lsfd_2q - LSFD with 2-quadrant pole-residue model (EMA / PSD+)
% =========================================================================
function [Phi, Hsyn] = lsfd_2q(Hi, si, poles, L)
% Fits the pole-residue model [Peeters 2004, Eq. 22]:
%   H(s) = sum_r {v_r}<l_r^T> / (s - lam_r)
%         + {v_r*}<l_r^H> / (s - conj(lam_r))
%         + LR - UR/s^2
%
% poles and L are in Hz convention (matching si = j*f_Hz).
% Only the upper-half poles (Im > 0) are passed in.

    P  = size(Hi, 1);
    M  = size(Hi, 2);
    NF = size(Hi, 3);
    Nm = numel(poles);

    % Build basis matrix: each column is a scalar basis function
    % Columns: 1/(s-lam_1), ..., 1/(s-lam_Nm),
    %          1/(s-conj(lam_1)), ..., 1/(s-conj(lam_Nm)),
    %          1,  1/s^2
    nCol = 2*Nm + 2;
    Lmat = zeros(NF, nCol);
    for r = 1:Nm
        Lmat(:, r)      = 1 ./ (si - poles(r));
        Lmat(:, Nm + r) = 1 ./ (si - conj(poles(r)));
    end
    Lmat(:, 2*Nm + 1) = 1;
    Lmat(:, 2*Nm + 2) = 1 ./ si.^2;

    % Guard zero frequency
    bad = ~isfinite(Lmat);
    if any(bad(:))
        for jj = 1:size(Lmat, 2)
            idx0 = find(bad(:, jj));
            idx1 = find(~bad(:, jj), 1);
            if ~isempty(idx0) && ~isempty(idx1)
                Lmat(idx0, jj) = Lmat(idx1, jj);
            end
        end
    end

    Phi  = zeros(P, Nm);
    Hsyn = zeros(P, M, NF);

    if M == 1
        % ---- SISO / SIMO ----
        Hcol = squeeze(Hi(:, 1, :)).';                % NF x P
        if P == 1, Hcol = Hcol(:); end

        coeffs = Lmat \ Hcol;                         % nCol x P
        Phi = coeffs(1:Nm, :).';                      % P x Nm

        Hsyn_2d = Lmat * coeffs;                      % NF x P
        for ik = 1:NF
            Hsyn(:, 1, ik) = Hsyn_2d(ik, :).';
        end
    else
        % ---- MIMO ----
        % Solve per input column, combine via participation factors.
        perInput = zeros(Nm, P, M);

        for j = 1:M
            Hj = squeeze(Hi(:, j, :)).';              % NF x P
            if P == 1, Hj = Hj(:); end

            cj = Lmat \ Hj;                           % nCol x P
            perInput(:, :, j) = cj(1:Nm, :);

            Hsyn_j = Lmat * cj;                       % NF x P
            for ik = 1:NF
                Hsyn(:, j, ik) = Hsyn_j(ik, :).';
            end
        end

        % Weighted mode shape combination
        %   perInput(r, :, j)^T = v_r * l_jr
        %   v_r = sum_j [ perInput(r,:,j)^T * conj(l_jr) ] / ||l_r||^2
        for r = 1:Nm
            lr = L(:, r);
            d = real(lr' * lr);
            if d < eps
                [~, jb] = max(abs(lr));
                Phi(:, r) = perInput(r, :, jb).' / lr(jb);
            else
                acc = zeros(P, 1);
                for j = 1:M
                    acc = acc + perInput(r, :, j).' * conj(lr(j));
                end
                Phi(:, r) = acc / d;
            end
        end
    end

    % Unity-normalise mode shapes
    for r = 1:Nm
        [~, ix] = max(abs(Phi(:, r)));
        Phi(:, r) = Phi(:, r) / Phi(ix, r);
    end
end


% =========================================================================
%  lsfd_4q - LSFD with 4-quadrant pole-residue model (raw OMA PSD)
% =========================================================================
function [Phi, Hsyn] = lsfd_4q(Hi, si, poles, L)
% Fits the 4-quadrant PSD pole-residue model:
%   S(s) = sum_r [ R_r/(s-lam_r) + R_r*/(s-conj(lam_r))
%                + B_r/(-s-conj(lam_r)) + B_r*/(-s-lam_r) ]
%
% poles and L are in Hz convention. Only upper-half poles passed in.

    P  = size(Hi, 1);
    M  = size(Hi, 2);
    NF = size(Hi, 3);
    Nm = numel(poles);

    % Block-structured coefficient matrix
    nBlkCol = 4 * Nm * P;
    Lmat = zeros(NF * P, nBlkCol);

    for ik = 1:NF
        s = si(ik);
        rw = (ik - 1)*P + (1:P);

        for r = 1:Nm
            c1 = 1 / (s - poles(r));
            c2 = 1 / (s - conj(poles(r)));
            c3 = 1 / (-s - conj(poles(r)));
            c4 = 1 / (-s - poles(r));

            cb1 = (r-1)*P + (1:P);
            cb2 = (Nm + r - 1)*P + (1:P);
            cb3 = (2*Nm + r - 1)*P + (1:P);
            cb4 = (3*Nm + r - 1)*P + (1:P);

            Lmat(rw, cb1) = c1 * eye(P);
            Lmat(rw, cb2) = c2 * eye(P);
            Lmat(rw, cb3) = c3 * eye(P);
            Lmat(rw, cb4) = c4 * eye(P);
        end
    end

    % Stack spectral data
    rhs = zeros(NF * P, M);
    for ik = 1:NF
        rhs((ik-1)*P + (1:P), :) = Hi(:, :, ik);
    end

    % Solve
    allRes = Lmat \ rhs;

    % Extract mode shapes
    Phi = zeros(P, Nm);
    for r = 1:Nm
        rb = (r-1)*P + (1:P);
        Rblk = allRes(rb, :);                         % P x M

        if M > 1 && norm(L(:, r)) > eps
            lr = L(:, r);
            Phi(:, r) = Rblk * conj(lr) / real(lr' * lr);
        else
            [U, ~, ~] = svd(Rblk, 'econ');
            Phi(:, r) = U(:, 1);
        end
    end

    % Unity-normalise
    for r = 1:Nm
        [~, ix] = max(abs(Phi(:, r)));
        Phi(:, r) = Phi(:, r) / Phi(ix, r);
    end

    % Reconstruct
    synStack = Lmat * allRes;
    Hsyn = zeros(P, M, NF);
    for ik = 1:NF
        Hsyn(:, :, ik) = synStack((ik-1)*P + (1:P), :);
    end
end
