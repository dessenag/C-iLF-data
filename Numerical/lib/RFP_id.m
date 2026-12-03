function [id, model, fit] = RFP_id(FRF, si, nn, varargin)
% RFP_ID  Global Rational Fraction Polynomial modal identification.
%
%   [id, model, fit] = RFP_id(FRF, si, nn)
%   [id, model, fit] = RFP_id(FRF, si, nn, 'NumOrder', n_num)
%   [id, model, fit] = RFP_id(FRF, si, nn, 'FreqRange', [f_lo, f_hi])
%
%   Self-contained Global Rational Fraction Polynomial (GRFP) method for
%   modal parameter estimation of SISO, SIMO and MIMO FRF data, following
%   Richardson and Formenti [2], [3]. The common denominator (global
%   poles) is estimated simultaneously from all channels, then each
%   channel numerator is recovered in closed form. Forsythe orthogonal
%   polynomials with the phase transformation (local function
%   rfp_forsythe) are used for numerical conditioning; they are built on
%   a frequency axis symmetric about zero, obtained by mirroring the
%   positive-frequency data, and converted back to ordinary coefficients
%   by rfp_ortho2poly. Poles are the roots of the denominator, paired into
%   complex conjugates and sorted by natural frequency; residues follow
%   from the partial-fraction formula and give the mode shapes. The FRF
%   dimension handling and the output format follow iLF.m [4], [5]. Called
%   by modal_identification.m and modal_timing.m.
%
%   INPUT
%   -----
%   FRF : complex array [P x M x N] (outputs x inputs x frequency lines);
%         a vector of length N or a [1 x 1 x N] array for SISO; a
%         [P x N] or [N x P] matrix for SIMO (the shorter dimension is
%         taken as outputs). Unit of the FRF data (e.g. accelerance); the
%         function does not depend on it.
%   si  : vector [N x 1] or [1 x N], frequency points in Hz, real or as
%         j*f; real values are converted to rad/s internally
%   nn  : positive integer scalar or vector, denominator order(s) n; each
%         order yields floor(n/2) modes
%   Name-Value options:
%       'NumOrder'  - numerator order, scalar, or vector with one entry
%                     per element of nn taken in descending order of nn
%                     (def: equal to the denominator order)
%       'FreqRange' - [f_lo, f_hi] in Hz, band used for the curve fit,
%                     compared with real si   (def: full range of si)
%
%   OUTPUT
%   ------
%   id    : struct array [1 x numel(nn)], one element per order, in
%           descending order of nn, fields:
%       .ident       - real matrix [(2 + P*M) x n_modes]: natural
%                      frequencies in Hz; damping ratios [-]; normalised
%                      real mode shapes (phi_norm)
%       .order       - integer, denominator order used
%       .poles       - complex matrix [n_modes x 2], poles in rad/s;
%                      column 1 the pole with Im >= 0, column 2 its
%                      conjugate
%       .freq_Hz     - real vector [1 x n_modes], natural frequencies in Hz
%       .zeta        - real vector [1 x n_modes], damping ratios [-]
%       .phi_complex - complex matrix [P*M x n_modes], complex mode shapes
%                      (equal to the residues)
%       .phi_norm    - real matrix [P*M x n_modes], mode shapes normalised
%                      to unit maximum magnitude, sign from the phase
%                      relative to channel 1
%       .residues    - complex matrix [P*M x n_modes], residues (FRF unit
%                      times rad/s)
%           Channel (output p, input m) is row (m - 1)*P + p.
%   model : struct array [1 x numel(nn)], same indexing as id, fields:
%       .a_coeffs    - cell [P*M x 1], each a complex vector
%                      [(n_num + 1) x 1] of numerator coefficients in
%                      ascending powers of s = j*omega (rad/s)
%       .b_coeffs    - complex vector [(n_den + 1) x 1], denominator
%                      coefficients in ascending powers of s
%       .poles       - complex matrix [n_modes x 2], as id.poles
%       .n_den       - integer, denominator order
%       .n_num       - integer, numerator order
%   fit   : struct array [1 x numel(nn)], same indexing as id, field:
%       .FRF_fit     - complex array [P x M x N], FRF reconstructed over
%                      the full si, same unit as FRF
%
%   DEPENDENCIES: none (local functions rfp_forsythe and rfp_ortho2poly)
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
%     [2] M. H. Richardson and D. L. Formenti, "Global curve fitting of
%         frequency response measurements using the rational fraction
%         polynomial method," in Proc. 3rd International Modal Analysis
%         Conference (IMAC), Orlando, FL, USA, 1985, pp. 390-397.
%     [3] M. H. Richardson and D. L. Formenti, "Parameter estimation from
%         frequency response measurements using rational fraction
%         polynomials," in Proc. 1st International Modal Analysis
%         Conference (IMAC), Orlando, FL, USA, 1982.
%     [4] G. Dessena and M. Civera, "Improved tangential
%         interpolation-based multi-input multi-output modal analysis of
%         a full aircraft,"
%         European Journal of Mechanics - A/Solids, vol. 110, p. 105495,
%         2025, doi: 10.1016/j.euromechsol.2024.105495.
%     [5] G. Dessena, "A tutorial for the improved Loewner Framework for
%         modal analysis," Software, Universidad Carlos III de Madrid,
%         2024, doi: 10.5281/zenodo.13863292.
% =========================================================================

%% =====================================================================
%  INPUT PARSING
% ======================================================================
p = inputParser;
addRequired(p, 'FRF');
addRequired(p, 'si',  @isnumeric);
addRequired(p, 'nn',  @isnumeric);
addParameter(p, 'NumOrder',  [],   @isnumeric);
addParameter(p, 'FreqRange', [],   @isnumeric);
parse(p, FRF, si, nn, varargin{:});

num_order_in = p.Results.NumOrder;
freq_range   = p.Results.FreqRange;

%% =====================================================================
%  FRF DIMENSION HANDLING  (same convention as iLF)
% ======================================================================
sizeF = size(FRF);
ndimF = length(sizeF);

if ndimF == 3
    P  = sizeF(1);  M  = sizeF(2);  NF = sizeF(3);
    Hi = FRF;
elseif ndimF == 2
    if min(sizeF) == 1
        FRF = FRF(:);
        P = 1;  M = 1;  NF = length(FRF);
        Hi = reshape(FRF, [1, 1, NF]);
    else
        if sizeF(1) > sizeF(2)
            FRF = FRF.';
        end
        P = size(FRF, 1);  M = 1;  NF = size(FRF, 2);
        Hi = reshape(FRF, [P, 1, NF]);
    end
else
    error('RFP_id:BadFRF', 'FRF must be a vector, 2-D, or 3-D array.');
end

n_ch = P * M;   % total number of channels

%% =====================================================================
%  FREQUENCY VECTOR
% ======================================================================
si = si(:);
N  = length(si);
if N ~= NF
    error('RFP_id:SizeMismatch', ...
        'Length of si (%d) must match FRF frequency dimension (%d).', N, NF);
end
% Work in rad/s (Laplace variable s = j*omega)
if all(imag(si) == 0)
    omega_full = 2 * pi * si;   % [rad/s], real
else
    omega_full = imag(si) .* (2*pi);
    if all(omega_full == 0)
        omega_full = real(si) * (2*pi);
    end
end

%% Apply optional frequency band restriction
if ~isempty(freq_range)
    band_mask = (si >= freq_range(1)) & (si <= freq_range(2));
else
    band_mask = true(N, 1);
end
omega = omega_full(band_mask);
L     = sum(band_mask);

% FRF restricted to band: P x M x L
Hi_band = Hi(:, :, band_mask);

% Flatten to (P*M) x L matrix of complex FRF values
H_mat = reshape(permute(Hi_band, [1,2,3]), [n_ch, L]);
%  Row k corresponds to channel (p,m): k = (m-1)*P + p

%% =====================================================================
%  SYMMETRIC FREQUENCY AXIS FOR ORTHOGONAL POLYNOMIALS
%  Richardson & Formenti require symmetric omega around zero so that
%  orthogonality holds exactly.  We mirror the positive-frequency data.
% ======================================================================
omega_sym = [-flipud(omega); omega];   % 2L x 1
H_sym     = [conj(H_mat(:, end:-1:1)), H_mat];   % n_ch x 2L

%% =====================================================================
%  ITERATE OVER REQUESTED MODEL ORDERS
% ======================================================================
nn_sorted  = sort(nn(:), 'descend');
n_orders   = length(nn_sorted);

for ij = 1 : n_orders
    n_den = nn_sorted(ij);

    % Numerator order: user-supplied or equal to denominator order
    if ~isempty(num_order_in)
        if isscalar(num_order_in)
            n_num = num_order_in;
        else
            n_num = num_order_in(ij);
        end
    else
        n_num = n_den;
    end

    % --- Generate orthogonal polynomials over symmetric omega axis ---
    w_num = ones(2*L, 1);                       % uniform weight for numerator
    w_den = sum(abs(H_sym).^2, 1).';            % |H|^2-weighted for denominator

    [phi, ~]   = rfp_forsythe(omega_sym, n_num, w_num);   % (2L) x (n_num+1)
    [theta, ~] = rfp_forsythe(omega_sym, n_den, w_den);   % (2L) x (n_den+1)

    % --- GRFP normal equations (Richardson & Formenti 1985, Fig. 6) ---
    % Denominator (common to all channels)
    %   (D_T - sum_k X_k' X_k) d = -sum_k X_k' h_k
    % where d = [d_0, ..., d_{n-1}]' (last coeff d_n = 1 is absorbed).

    % theta_trunc: (2L) x n_den  (all columns except the last)
    theta_trunc = theta(:, 1:end-1);

    LHS_den = zeros(n_den, n_den);
    RHS_den = zeros(n_den, 1);

    c_list = cell(n_ch, 1);   % orthogonal numerator coefficients per channel

    for k = 1 : n_ch
        Hk = H_sym(k, :).';   % (2L) x 1

        % T_k = theta_trunc .* Hk  (broadcast)
        T_k = theta_trunc .* Hk;                  % (2L) x n_den

        % D_{T,k} diagonal matrix: sum_l |T_{k,l}|^2
        d_T_k = sum(abs(T_k).^2, 1).';            % n_den x 1

        % X_k = -Re(phi' * T_k)
        X_k = -real(phi' * T_k);                  % (n_num+1) x n_den

        % W_k = Hk .* theta(:, end)  (last column of theta)
        W_k = Hk .* theta(:, end);

        % H_k = Re(phi' * W_k)
        h_k = real(phi' * W_k);                   % (n_num+1) x 1

        LHS_den = LHS_den + diag(d_T_k) - X_k' * X_k;
        RHS_den = RHS_den - X_k' * h_k;

        % Store for numerator recovery
        c_list{k} = struct('X_k', X_k, 'h_k', h_k);
    end

    % Solve for orthogonal denominator coefficients d (length n_den)
    d_ortho = LHS_den \ RHS_den;

    % Recover numerator orthogonal coefficients for each channel
    c_ortho = cell(n_ch, 1);
    for k = 1 : n_ch
        c_ortho{k} = c_list{k}.h_k - c_list{k}.X_k * d_ortho;
    end

    % --- Convert orthogonal -> ordinary polynomial coefficients ---
    % Denominator (append d_n = 1)
    [~, Gamma_den] = rfp_forsythe(omega_sym, n_den, w_den);
    d_full  = [d_ortho; 1];
    b_coeffs = rfp_ortho2poly(d_full, Gamma_den);   % (n_den+1) x 1

    [~, Gamma_num] = rfp_forsythe(omega_sym, n_num, w_num);
    a_coeffs = cell(n_ch, 1);
    for k = 1 : n_ch
        a_coeffs{k} = rfp_ortho2poly(c_ortho{k}, Gamma_num);   % (n_num+1) x 1
    end

    % --- Extract poles from denominator roots ---
    lambdas   = roots(flipud(b_coeffs));   % roots of b_0 + b_1*s + ...
    n_modes   = floor(length(lambdas) / 2);

    % Pair conjugates: take the one with positive imaginary part
    [lambdas_sorted, ~] = sort(lambdas, 'ComparisonMethod', 'abs');
    pole_pos  = zeros(n_modes, 1);   % complex poles (Im > 0)
    pole_conj = zeros(n_modes, 1);   % their conjugates
    used      = false(length(lambdas_sorted), 1);
    m_idx     = 0;
    for ii = 1 : length(lambdas_sorted)
        if used(ii), continue; end
        p_ref = lambdas_sorted(ii);
        dists = abs(lambdas_sorted - conj(p_ref));
        dists(ii) = Inf;
        dists(used) = Inf;
        [~, jj] = min(dists);
        used(ii) = true;  used(jj) = true;
        m_idx = m_idx + 1;
        if imag(p_ref) >= 0
            pole_pos(m_idx)  = p_ref;
            pole_conj(m_idx) = lambdas_sorted(jj);
        else
            pole_pos(m_idx)  = lambdas_sorted(jj);
            pole_conj(m_idx) = p_ref;
        end
        if m_idx == n_modes, break; end
    end

    % Sort by natural frequency (ascending)
    omega_n  = abs(pole_pos);
    [~, srt] = sort(omega_n);
    pole_pos  = pole_pos(srt);
    pole_conj = pole_conj(srt);
    omega_n   = omega_n(srt);
    freq_Hz   = omega_n / (2*pi);
    zeta      = -real(pole_pos) ./ omega_n;

    poles_out = [pole_pos, pole_conj];   % n_modes x 2

    % --- Compute residues via partial-fraction formula ---
    % R_{k,r} = N_k(lambda_r) / D'(lambda_r)
    % where D'(s) = dD/ds evaluated at s = lambda_r.
    % Equivalently: R = N(lambda_r) / prod_{j != r}(lambda_r - lambda_j)
    % using the factored denominator.

    all_poles  = [pole_pos; pole_conj];   % all 2*n_modes poles
    residues   = zeros(n_ch, n_modes);

    for k = 1 : n_ch
        ak = a_coeffs{k};                     % (n_num+1) x 1
        for r = 1 : n_modes
            lr = pole_pos(r);
            % Numerator evaluated at lr: sum_i a_i * lr^i
            powers_r = lr .^ (0 : n_num).';
            N_at_lr  = ak' * powers_r;
            % Factored denominator excluding (s - lr):
            other_poles = all_poles;
            other_poles(r) = [];            % remove pole_pos(r)
            D_prime = prod(lr - other_poles);
            residues(k, r) = N_at_lr / D_prime;
        end
    end

    % --- Mode shapes from residues ---
    % phi_{k,r} proportional to residue R_{k,r} (up to a complex scalar).
    % Normalise: unit max magnitude, phase relative to channel 1.
    phi_complex = residues;                          % n_ch x n_modes
    mod_val     = abs(phi_complex);
    mod_norm    = mod_val ./ max(mod_val, [], 1);
    ph          = angle(phi_complex);
    ph1         = ph - ph(1, :);
    phi_norm    = mod_norm .* sign(cos(ph1));        % real-valued shapes

    % --- Fitted FRF ---
    FRF_fit = zeros(P, M, N);
    for ii = 1 : N
        s_i = 1j * omega_full(ii);
        H_i = zeros(P, M);
        for k = 1 : n_ch
            p_out = mod(k-1, P) + 1;
            m_out = floor((k-1) / P) + 1;
            pow_s = s_i .^ (0 : n_num).';
            num_val = a_coeffs{k}' * pow_s;
            pow_s_d = s_i .^ (0 : n_den).';
            den_val = b_coeffs' * pow_s_d;
            H_i(p_out, m_out) = num_val / den_val;
        end
        FRF_fit(:, :, ii) = H_i;
    end

    % --- Pack outputs ---
    % ident: [freq_Hz; zeta; phi_norm], of size (2+n_ch) x n_modes
    ident_out = [freq_Hz.'; zeta.'; phi_norm];

    id(ij).ident       = ident_out;
    id(ij).order       = n_den;
    id(ij).poles       = poles_out;
    id(ij).freq_Hz     = freq_Hz.';
    id(ij).zeta        = zeta.';
    id(ij).phi_complex = phi_complex;
    id(ij).phi_norm    = phi_norm;
    id(ij).residues    = residues;

    model(ij).a_coeffs = a_coeffs;
    model(ij).b_coeffs = b_coeffs;
    model(ij).poles    = poles_out;
    model(ij).n_den    = n_den;
    model(ij).n_num    = n_num;

    fit(ij).FRF_fit    = FRF_fit;
end

end   % =====================  END RFP_id  =============================


%% =====================================================================
%  LOCAL HELPER: FORSYTHE ORTHOGONAL POLYNOMIAL RECURSION
% ======================================================================
function [phi_complex, Gamma] = rfp_forsythe(omegas, order, weights)
%RFPFORSYTHE  Forsythe recursion + phase transform for RFP.
%
%  phi_complex - (length(omegas)) x (order+1) complex orthogonal basis.
%  Gamma       - (order+1) x (order+1) conversion matrix (orthogonal->ordinary).
%                Gamma(k+1, j+1) = coeff of omega^j in the k-th real Forsythe poly.
%
%  The orthogonality holds over the supplied omega / weight pair:
%    sum_l conj(phi_l,j) * phi_l,k * w_l = delta_{j,k}
%  This requires omegas to be symmetric about zero (positive + negative freqs).

L  = length(omegas);
omegas  = omegas(:);
weights = weights(:);

F     = zeros(L, order+1);    % real Forsythe polynomials
G     = zeros(L, order+1);
V     = zeros(order+1, 1);
Gamma = zeros(order+1, order+1);
coeffs = zeros(order+1, order+1);   % coeffs(k+1, j+1) = coeff of omega^j in F_k

% k = 0
p0       = 1 / sqrt(sum(weights));
F(:, 1)  = p0;
coeffs(1, 1) = p0;   % F_0 = p0 * omega^0
Gamma(1, 1)  = p0;

% k = 1
G(:, 2)  = omegas .* F(:, 1);
nrm      = sqrt(sum(G(:, 2).^2 .* weights));
F(:, 2)  = G(:, 2) / nrm;
p1       = p0 / nrm;
coeffs(2, 2)  = p1;   % F_1 = p1 * omega^1
Gamma(2, 2)   = p1;

% k >= 2
for k = 2 : order
    V(k) = sum(omegas .* F(:, k) .* F(:, k-1) .* weights);
    G(:, k+1) = omegas .* F(:, k) - V(k) .* F(:, k-1);
    nrm = sqrt(sum(G(:, k+1).^2 .* weights));
    if nrm < eps
        warning('rfp_forsythe: near-zero norm at order %d; basis may be rank-deficient.', k);
        nrm = 1;
    end
    F(:, k+1) = G(:, k+1) / nrm;

    % Update coefficient array:  F_k = (omega*F_{k-1} - V_k*F_{k-2}) / nrm
    tmp = zeros(order+1, 1);
    for i = 1 : order
        tmp(i+1) = tmp(i+1) + coeffs(k, i);   % shift coeffs up by 1 power
    end
    for i = 1 : order+1
        tmp(i) = tmp(i) - V(k) * coeffs(k-1, i);
    end
    coeffs(k+1, :) = tmp / nrm;
    Gamma(k+1, :)  = coeffs(k+1, :);
end

% Phase transform: phi_{l,k} = i^k * F_{l,k}
phi_complex = zeros(L, order+1);
for k = 0 : order
    phi_complex(:, k+1) = (1j^k) .* F(:, k+1);
end

end   % ================  END rfp_forsythe  ============================


%% =====================================================================
%  LOCAL HELPER: ORTHOGONAL -> ORDINARY POLYNOMIAL COEFFICIENTS
% ======================================================================
function a = rfp_ortho2poly(c, Gamma)
%RFPORTHO2POLY  Convert orthogonal-polynomial coefficients to ordinary.
%
%  c     - (order+1) x 1 orthogonal coefficients
%  Gamma - (order+1) x (order+1) conversion matrix from rfp_forsythe
%  a     - (order+1) x 1 ordinary coefficients of sum_k a_k*(i*omega)^k
%
%  The relation is:  sum_k c_k * phi_k(i*omega)
%                  = sum_k a_k * (i*omega)^k
%  where phi_k(i*omega) = i^k * F_k(omega) and F_k has real coeffs Gamma.
%  Therefore: a_j = sum_{k>=j} c_k * Gamma(k+1, j+1) * i^(k-j).

order = length(c) - 1;
a     = zeros(order+1, 1);
for j = 0 : order
    for k = j : order
        a(j+1) = a(j+1) + c(k+1) * Gamma(k+1, j+1) * (1j)^(k-j);
    end
end

end   % ================  END rfp_ortho2poly  ==========================
