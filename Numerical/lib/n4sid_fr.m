function [IDENT, fit] = n4sid_fr(data, si, nn, varargin)
% N4SID_FR  Subspace (N4SID) modal identification from FRF or time data.
%
%   [IDENT, fit] = n4sid_fr(data, si, nn)
%   [IDENT, fit] = n4sid_fr(data, si, nn, 'Fit', fit_mode)
%   [IDENT, fit] = n4sid_fr(data, si, nn, 'fs', fs)
%   [IDENT, fit] = n4sid_fr(data, si, nn, 'NBlock', i_block)
%   IDENT = n4sid_fr(data, si, nn, 'Fit', 'none', ...)
%
%   Self-contained N4SID (Numerical algorithms for Subspace State Space
%   System IDentification) modal parameter identification of SISO, SIMO
%   and MIMO systems, following the oblique-projection formulation of
%   Van Overschee and De Moor [2], [3]. The domain is detected from data:
%     complex array -> FRF (frequency domain), identified with the
%                      frequency-domain subspace method of McKelvey,
%                      Akcay and Ljung [4], as in the System
%                      Identification Toolbox, without FRF-to-IRF
%                      conversion; each input channel is a deterministic
%                      unit input at every frequency
%     cell {U, Y}   -> input-output time domain, a single multi-input
%                      experiment (M inferred from U)
%     real array    -> output-only IRF or free-decay data, treated as M
%                      unit-impulse experiments, one per input channel
%   Unlike ERA, which starts from the Markov parameters (impulse
%   response), N4SID builds block-Hankel matrices directly from the raw
%   input-output records and extracts the state sequence by an oblique
%   projection, which removes the influence of the future input from the
%   future output, projected onto the past; it therefore copes with
%   non-impulsive, noisy excitation (the {U, Y} path). IRF data are
%   handled as separate noise-free unit-impulse experiments, concatenated
%   before the joint SVD and regression ([3], on combining data from
%   multiple experiments). For each order, A and C come from the extended
%   observability matrix, the poles from eig(A) mapped to continuous time,
%   and the mode shapes from the residues C*V and V\B; only poles with
%   Im > 0 are kept. The output format follows iLF.m [5]. Called by
%   modal_identification.m and modal_timing.m with 'Fit', 'none'.
%
%   INPUT
%   -----
%   data : one of
%          - complex array [P x M x N], FRF (frequency domain);
%          - real array [P x M x N], IRF or free-decay response;
%          - cell {U, Y}: U real [M x N] or [N x M], inputs; Y real
%            [P x N] or [N x P], outputs (a 3-D Y is not supported).
%          A vector of length N is SISO; a [P x N] or [N x P] matrix is
%          SIMO (the shorter dimension is taken as outputs). Unit of the
%          data (e.g. accelerance); the identification does not depend
%          on it.
%   si   : real vector of length N: frequency lines in Hz for FRF data,
%          with 0 < f <= fs/2; time vector in s for time-domain data,
%          with uniform step dt = si(2) - si(1)
%   nn   : positive integer scalar or vector, full model order(s), capped
%          at the number of available singular values; even orders give
%          complete conjugate pairs
%   Name-Value options:
%       'Fit'    - reconstruction domain: 'auto' (frequency for FRF data,
%                  time otherwise), 'time' (IRF), 'freq' (FRF), 'both',
%                  or 'none' (no reconstruction; the per-order loops over
%                  N samples x n_modes otherwise dominate the run time
%                  for long records)                     (def: 'auto')
%       'fs'     - positive scalar, sampling frequency in Hz, used for
%                  FRF data            (def: 2*(si(end) + si(2) - si(1)))
%       'NBlock' - positive integer, number of block rows i of the
%                  past/future (time) or shift-stacked (frequency) block
%                  matrices; increase for noisy data. It is clipped to
%                  at least max(ceil(max(nn)/P) + 1, 2) and at most
%                  floor((N_e - 1)/3) in the time domain (N_e the
%                  shortest experiment) or floor((2*M*N - 2 - max(nn))/M)
%                  in the frequency domain               (def: max(nn) + 4)
%
%   OUTPUT
%   ------
%   IDENT : struct array [1 x numel(nn)], one element per order, in the
%           order given in nn, fields:
%       .ident       - real matrix [(2 + P*M) x n_modes]: natural
%                      frequencies in Hz; damping ratios [-]; normalised
%                      real mode shapes (phi_norm)
%       .order       - integer, model order nn(i)
%       .freq_Hz     - real vector [1 x n_modes], natural frequencies in Hz
%       .zeta        - real vector [1 x n_modes], damping ratios [-]
%       .poles       - complex matrix [n_modes x 2], poles in rad/s;
%                      column 1 the pole with Im > 0, column 2 its
%                      conjugate
%       .phi_complex - complex matrix [P*M x n_modes], residue mode shapes
%       .phi_raw     - real matrix [P*M x n_modes], magnitudes of
%                      phi_complex (unnormalised)
%       .phi_norm    - real matrix [P*M x n_modes], mode shapes normalised
%                      to unit maximum magnitude, sign from the phase
%                      relative to channel 1
%       .L           - complex matrix [M x n_modes], modal participation
%                      factors
%           Channel (output p, input m) is row (m - 1)*P + p.
%   fit   : struct array [1 x numel(nn)], same indexing as IDENT; not
%           assigned when 'Fit' is 'none' (request IDENT only). Fields:
%       .IRF_fit     - real array [P x M x N_t], reconstructed IRF
%                      ('time' or 'both')
%       .t           - real vector [N_t x 1], time axis of IRF_fit in s
%                      (2*N samples of step 1/fs for FRF data)
%       .FRF_fit     - complex array [P x M x N_f], reconstructed FRF,
%                      evaluated in the z-domain ('freq' or 'both')
%       .f           - real vector [N_f x 1], frequency axis of FRF_fit in
%                      Hz (si for FRF data, 0 to fs/2 otherwise)
%
%   DEPENDENCIES: none (local function oblique_projection)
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
%     [2] P. Van Overschee and B. De Moor, "N4SID: Subspace algorithms
%         for the identification of combined deterministic-stochastic
%         systems," Automatica, vol. 30, no. 1, pp. 75-93, 1994,
%         doi: 10.1016/0005-1098(94)90230-5.
%     [3] P. Van Overschee and B. De Moor, Subspace Identification for
%         Linear Systems. Kluwer Academic Publishers, 1996.
%     [4] T. McKelvey, H. Akcay, and L. Ljung, "Subspace-based
%         multivariable system identification from frequency response
%         data," IEEE Transactions on Automatic Control, vol. 41, no. 7,
%         pp. 960-979, 1996, doi: 10.1109/9.508900.
%     [5] G. Dessena and M. Civera, "Improved tangential
%         interpolation-based multi-input multi-output modal analysis of
%         a full aircraft," European Journal of Mechanics - A/Solids,
%         vol. 110, p. 105495, 2025,
%         doi: 10.1016/j.euromechsol.2024.105495.
% =========================================================================

%% =====================================================================
%  INPUT PARSING
% ======================================================================
p = inputParser;
addRequired(p, 'data');
addRequired(p, 'si',  @isnumeric);
addRequired(p, 'nn',  @isnumeric);
addParameter(p, 'Fit',    'auto', ...
    @(x) any(strcmpi(x, {'auto','time','freq','both','none'})));
addParameter(p, 'fs',     [],  @isnumeric);
addParameter(p, 'NBlock', [],  @isnumeric);
parse(p, data, si, nn, varargin{:});

fit_mode = lower(p.Results.Fit);
fs_in    = p.Results.fs;
nb_in    = p.Results.NBlock;

%% =====================================================================
%  DOMAIN / FORMAT DETECTION
% ======================================================================
is_cell  = iscell(data);       % input-output time domain: {U, Y}
is_freq  = ~is_cell && ~isreal(data);   % complex array -> FRF
is_time  = ~is_cell && ~is_freq;        % real array -> IRF / free-decay

%% =====================================================================
%  DATA DIMENSION HANDLING  (same convention as RFP_id)
% ======================================================================
if is_cell
    % Input-output: data = {U, Y}, a single multi-input experiment
    U_raw = data{1};   % M x N  (inputs)
    Y_raw = data{2};   % P x N  (outputs)
    if size(U_raw,1) > size(U_raw,2), U_raw = U_raw.'; end
    M = size(U_raw,1);
    sizeY = size(Y_raw);
    if length(sizeY) == 3
        error('n4sid_fr:BadData', ...
            ['Cell {U,Y} input requires Y as a P x N matrix (single ', ...
             'multi-input experiment); a 3-D P x M x N array is not supported.']);
    end
    if min(sizeY) == 1
        Y_raw = Y_raw(:).';
        P = 1;  ND = length(Y_raw);
    else
        if sizeY(1) > sizeY(2), Y_raw = Y_raw.'; end
        P = size(Y_raw,1);  ND = size(Y_raw,2);
    end
    if size(U_raw,2) ~= ND
        error('n4sid_fr:SizeMismatch', ...
            'U (%d samples) and Y (%d samples) must have the same length.', ...
            size(U_raw,2), ND);
    end
else
    sizeD = size(data);
    ndimD = length(sizeD);
    if ndimD == 3
        P  = sizeD(1);  M  = sizeD(2);  ND = sizeD(3);
        Di = data;
    elseif ndimD == 2
        if min(sizeD) == 1
            data = data(:);
            P = 1;  M = 1;  ND = length(data);
            Di = reshape(data, [1,1,ND]);
        else
            if sizeD(1) > sizeD(2), data = data.'; end
            P = size(data,1);  M = 1;  ND = size(data,2);
            Di = reshape(data, [P,1,ND]);
        end
    else
        error('n4sid_fr:BadData', 'data must be a vector, 2-D, 3-D array, or cell {U,Y}.');
    end
end

n_ch = P * M;

si = si(:);
if length(si) ~= ND
    error('n4sid_fr:SizeMismatch', ...
        'Length of si (%d) must match data sample dimension (%d).', length(si), ND);
end

%% =====================================================================
%  BUILD LIST OF EXPERIMENTS  {Ue (M x N_e), Ye (P x N_e)}
%  (is_freq is handled separately below, in the frequency-domain block
%  matrices, and does not populate `experiments`.)
% ======================================================================
if is_freq
    %% --- Frequency-domain setup (McKelvey, Akcay & Ljung, 1996), as in
    %  the System Identification Toolbox (idpack.ssdata.fsub_estim, called
    %  from n4sid_frequency for FRD/idfrd data), with no FRF -> IRF
    %  conversion. A plain FRF has no separate noisy U_k/Y_k pair, since
    %  the input is already divided out, so each input channel is treated
    %  as a deterministic "unit input at every frequency" experiment: the
    %  frequency-domain counterpart of the unit-impulse experiments of the
    %  time-domain array path below.
    f_vec = si;
    if ~isempty(fs_in)
        fs = fs_in;
    else
        df = f_vec(2) - f_vec(1);
        fs = 2 * (f_vec(end) + df);
    end
    dt = 1 / fs;
    w_col = 2 * pi * f_vec * dt;   % normalised angular frequency, in (0, pi]
    if any(w_col <= 0) || any(w_col > pi * (1 + sqrt(eps)))
        error('n4sid_fr:BadFreq', ...
            'Frequency-domain input requires 0 < f < fs/2 (or fs set via ''fs'').');
    end

    Nf = ND;
    w_all = repmat(w_col(:), M, 1);          % (M*Nf) x 1
    y_all = zeros(M * Nf, P);
    u_all = zeros(M * Nf, M);
    for m = 1 : M
        rows = (m - 1) * Nf + (1 : Nf);
        y_all(rows, :) = reshape(Di(:, m, :), [P, Nf]).';
        u_all(rows, m) = 1;
    end
    % Used only when the caller requests 'Fit','time' or 'both' (the
    % default for frequency-domain input is 'freq'); the length equals the
    % two-sided IRF length of an IFFT of the FRF, so the optional IRF
    % reconstruction has a consistent time axis.
    t_vec = (0 : 2*Nf - 1).' * dt;

elseif is_cell
    %% --- Raw input-output: single experiment ---
    dt    = si(2) - si(1);
    fs    = 1 / dt;
    t_vec = si;
    n_exp = 1;
    experiments(1).Ue = U_raw;
    experiments(1).Ye = Y_raw;

else
    %% --- Real array: IRF/Markov parameters -> M unit-impulse experiments ---
    dt    = si(2) - si(1);
    fs    = 1 / dt;
    t_vec = si;
    N_e   = ND;

    n_exp = M;
    experiments(n_exp) = struct('Ue', [], 'Ye', []);
    for m = 1 : M
        Ue = zeros(M, N_e);  Ue(m, 1) = 1;
        experiments(m).Ue = Ue;
        experiments(m).Ye = reshape(Di(:, m, :), [P, N_e]);
    end
end

%% Default fit domain
if strcmpi(fit_mode, 'auto')
    fit_mode = 'time';
    if is_freq, fit_mode = 'freq'; end
end

do_time_fit = any(strcmpi(fit_mode, {'time','both'}));
do_freq_fit = any(strcmpi(fit_mode, {'freq','both'}));

%% Frequency axis for FRF synthesis
if do_freq_fit
    if is_freq
        f_synth = si;
    else
        N_fft_s = length(t_vec);
        f_synth = (0 : floor(N_fft_s/2)).' / (N_fft_s * dt);
    end
    omega_synth = 2 * pi * f_synth;
end

%% =====================================================================
%  BLOCK-ROW COUNT "i"/"q" FOR PAST/FUTURE (TIME) OR SHIFT-STACKED
%  (FREQUENCY) BLOCK MATRICES
% ======================================================================
n_max = max(nn);
if is_freq
    Ntot = M * Nf;
    i_block = n_max + 4;
    if ~isempty(nb_in), i_block = nb_in; end
    % fsub_estim's size requirement: 2*Ntot - 2 >= n_max + i_block*M
    i_block = min(i_block, floor((2 * Ntot - 2 - n_max) / max(M,1)));
    i_block = max(i_block, ceil(n_max / max(P,1)) + 1);
    i_block = max(i_block, 2);
else
    N_e_min = min(arrayfun(@(e) size(e.Ye, 2), experiments));
    i_block = n_max + 4;
    if ~isempty(nb_in), i_block = nb_in; end
    i_block = min(i_block, floor((N_e_min - 1) / 3));
    i_block = max(i_block, ceil(n_max / max(P,1)) + 1);
    i_block = max(i_block, 2);
end

if is_freq
    %% =====================================================================
    %  FREQUENCY-DOMAIN BLOCK MATRICES  (McKelvey, Akcay & Ljung, 1996;
    %  as in idpack.ssdata.fsub_estim). Each block row is the row above
    %  phase-shifted by the diagonal z-domain shift operator exp(i*w_k),
    %  applied per frequency point, which is the frequency-domain analogue
    %  of the time-domain block-Hankel row shift.
    % ======================================================================
    Fshift = spdiags(exp(1i * w_all), 0, Ntot, Ntot);
    Yb = zeros(i_block * P, Ntot);  Yb(1:P, :) = y_all.';
    Ub = zeros(i_block * M, Ntot);  Ub(1:M, :) = u_all.';
    for k = 1 : i_block - 1
        Yb(k*P+1:(k+1)*P, :) = Yb((k-1)*P+1:k*P, :) * Fshift;
        Ub(k*M+1:(k+1)*M, :) = Ub((k-1)*M+1:k*M, :) * Fshift;
    end

    % Unweighted projection (mode.alg='proj' in fsub_estim): QR, then SVD of
    % the "future output" block projected orthogonally to the "future
    % input" block, the frequency-domain analogue of the oblique projection.
    Hqr = [real(Ub), imag(Ub); real(Yb), imag(Yb)];
    Rfull = triu(qr(Hqr.')).';
    rc = size(Rfull, 2);
    r22end = min(rc, P*i_block + M*i_block);
    R22 = Rfull(M*i_block+1:end, M*i_block+1:r22end);
    [~, S_full, U_full] = svd(R22.', 'econ');   % U_full plays the role of E in fsub_estim
else
    %% =====================================================================
    %  PER-EXPERIMENT OBLIQUE PROJECTIONS (time domain)
    %  O_i   = Yf   / Uf   (along) [Up;Yp]     for Gamma_i, X_i
    %  O_im1 = Yf1  / Uf1  (along) [Up1;Yp1]   for Gamma_{i-1}, X_{i+1}
    %  (Up1/Yp1 extend the past by one sample taken from the original future;
    %   Uf1/Yf1 are the original future without its first block row.)
    % ======================================================================
    Oi_list   = cell(n_exp, 1);
    Oim1_list = cell(n_exp, 1);
    Ui_list   = cell(n_exp, 1);
    Yi_list   = cell(n_exp, 1);

    for e = 1 : n_exp
        Ue = experiments(e).Ue;   % M x N_e
        Ye = experiments(e).Ye;   % P x N_e
        N_e = size(Ue, 2);
        j_e = N_e - 2*i_block + 1;

        Up = zeros(M*i_block, j_e);  Uf = zeros(M*i_block, j_e);
        Yp = zeros(P*i_block, j_e);  Yf = zeros(P*i_block, j_e);
        for k = 0 : i_block-1
            Up(k*M+1:(k+1)*M, :) = Ue(:, k+1 : k+j_e);
            Uf(k*M+1:(k+1)*M, :) = Ue(:, i_block+k+1 : i_block+k+j_e);
            Yp(k*P+1:(k+1)*P, :) = Ye(:, k+1 : k+j_e);
            Yf(k*P+1:(k+1)*P, :) = Ye(:, i_block+k+1 : i_block+k+j_e);
        end
        Wp = [Up; Yp];
        Oi_list{e} = oblique_projection(Yf, Uf, Wp);

        Up1 = [Up; Uf(1:M, :)];
        Yp1 = [Yp; Yf(1:P, :)];
        Uf1 = Uf(M+1:end, :);
        Yf1 = Yf(P+1:end, :);
        Wp1 = [Up1; Yp1];
        Oim1_list{e} = oblique_projection(Yf1, Uf1, Wp1);

        Ui_list{e} = Uf(1:M, :);
        Yi_list{e} = Yf(1:P, :);
    end

    O_i_all = [Oi_list{:}];   % (P*i_block) x sum(j_e)

    %% SVD of O_i_all, computed once, truncated per order inside the loop
    [U_full, S_full, V_full] = svd(O_i_all, 'econ'); % V_full unused
end

%% =====================================================================
%  ITERATE OVER REQUESTED ORDERS
% ======================================================================
for i = 1 : length(nn)
    n = nn(i);
    n_use = min(n, size(S_full,1));

    if is_freq
        %% --- Extended observability matrix via Kung's shift-invariance
        %  method, unweighted (K=I; fsub_estim's mode.alg='proj' default) ---
        EE = U_full(:, 1:n_use);        % (P*i_block) x n_use
        C  = EE(1:P, :);
        A  = EE(1:(i_block-1)*P, :) \ EE(P+1:i_block*P, :);
        A  = conj(A);   % matches fsub_estim's convention

        %% --- B via over-determined least-squares frequency-response fit
        %  (fsub_estim's approach): regress the identified model's
        %  frequency response C*(exp(i*w)*I-A)^-1 against the true FRF
        %  data at every measured frequency, using the known synthetic
        %  input u_all. D is fixed at 0 (no feedthrough needed for modal
        %  parameter extraction).
        In = eye(n_use);
        Rreg = zeros(Ntot * P, n_use * M);
        for k = 1 : Ntot
            Gk = C / (exp(1i * w_all(k)) * In - A);   % P x n_use
            for mIn = 1 : M
                if u_all(k, mIn) == 0, continue; end
                rows = (k-1)*P + (1:P);
                cols = (mIn-1)*n_use + (1:n_use);
                Rreg(rows, cols) = u_all(k, mIn) * Gk;
            end
        end
        Hreg = y_all.'; Hreg = Hreg(:);
        Rr = [real(Rreg); imag(Rreg)];
        Hr = [real(Hreg); imag(Hreg)];
        Bvec = Rr \ Hr;
        B = reshape(Bvec, n_use, M);
    else
        %% --- Extended observability matrix and its shift-invariant slice ---
        Un = U_full(:, 1:n_use);
        Sn = diag(S_full(1:n_use, 1:n_use));
        Gamma_i   = Un * diag(sqrt(Sn));            % (P*i_block) x n_use
        Gamma_im1 = Gamma_i(1 : (i_block-1)*P, :);   % shift-invariant sub-block

        %% --- Per-experiment state sequences, concatenated across experiments ---
        Xi_all   = [];
        Xip1_all = [];
        Ui_all   = [];
        Yi_all   = [];
        for e = 1 : n_exp
            Xi_e   = pinv(Gamma_i)   * Oi_list{e};
            Xip1_e = pinv(Gamma_im1) * Oim1_list{e};
            Xi_all   = [Xi_all,   Xi_e];
            Xip1_all = [Xip1_all, Xip1_e];
            Ui_all   = [Ui_all,   Ui_list{e}];
            Yi_all   = [Yi_all,   Yi_list{e}];
        end

        %% --- Joint least-squares regression for A, B, C, D ---
        Theta = [Xip1_all; Yi_all] * pinv([Xi_all; Ui_all]);
        A = Theta(1:n_use, 1:n_use);
        B = Theta(1:n_use, n_use+1:end);
        C = Theta(n_use+1:end, 1:n_use);
    end

    %% --- Eigendecomposition ---
    [V_eig, D_eig] = eig(A);
    lambda_dt_all  = diag(D_eig);

    %% --- Continuous-time poles ---
    s_ct_all     = log(lambda_dt_all) / dt;
    omega_n_all  = abs(s_ct_all);
    [~, srt_all] = sort(omega_n_all);
    s_ct_all     = s_ct_all(srt_all);
    lambda_dt_all = lambda_dt_all(srt_all);
    V_eig        = V_eig(:, srt_all);

    %% --- Modal output and input matrices ---
    PHI_out = C * V_eig;      % P x n_use  (output mode shapes per mode)
    B_modal = V_eig \ B;      % n_use x M  (modal input matrix)

    %% --- Select Im > 0 poles ---
    idx_pair = imag(s_ct_all) > 0;
    s_pos    = s_ct_all(idx_pair);
    lam_pos  = lambda_dt_all(idx_pair);

    fn_raw  = abs(s_pos) / (2*pi);
    dr_raw  = -real(s_pos) ./ abs(s_pos);
    n_modes_raw = length(s_pos);

    %% --- Build n_ch x n_modes residue matrix ---
    %  R_{(m-1)*P+p, r} = PHI_out(p,r) * B_modal(r,m)
    PHI_pair   = PHI_out(:, idx_pair);      % P x n_modes_raw
    B_pair     = B_modal(idx_pair, :);      % n_modes_raw x M
    phi_complex = zeros(n_ch, n_modes_raw);
    for r = 1 : n_modes_raw
        for m = 1 : M
            rows = (m-1)*P + 1 : m*P;
            phi_complex(rows, r) = PHI_pair(:,r) * B_pair(r,m);
        end
    end

    %% --- Sanitise ---
    assembled  = [fn_raw(:)'; dr_raw(:)'; real(phi_complex); imag(phi_complex)];
    valid      = all(isfinite(assembled), 1);
    fn          = fn_raw(valid);
    dr          = dr_raw(valid);
    phi_complex = phi_complex(:, valid);
    s_pos_v     = s_pos(valid);
    lam_pos_v   = lam_pos(valid);
    n_modes     = length(fn);

    %% --- Mode shape quantities ---
    phi_raw  = abs(phi_complex);
    mod_val  = phi_raw ./ max(phi_raw, [], 1);
    ph       = angle(phi_complex);
    ph1      = ph - ph(1,:);
    phi_norm = mod_val .* sign(cos(ph1));

    %% --- Poles [rad/s] ---
    omega_nm   = abs(s_pos_v);
    sigma_v    = dr(:)' .* omega_nm;
    omega_dv   = omega_nm .* sqrt(max(1 - dr(:)'.^2, 0));
    poles_pos  = -sigma_v + 1j*omega_dv;
    poles_conj = -sigma_v - 1j*omega_dv;
    poles_out  = [poles_pos(:), poles_conj(:)];

    %% --- Modal participation factors L (M x n_modes) ---
    L_out = conj(B_pair(valid, :).');   % M x n_modes

    %% --- FIT: IRF reconstruction ---
    if do_time_fit
        N_t_fit = length(t_vec);
        IRF_fit = zeros(P, M, N_t_fit);
        for q = 1 : N_t_fit
            H_q = zeros(n_ch, 1);
            for r = 1 : n_modes
                lr  = lam_pos_v(r);
                H_q = H_q + phi_complex(:,r) .* lr^(q-1) ...
                           + conj(phi_complex(:,r)) .* conj(lr)^(q-1);
            end
            IRF_fit(:,:,q) = reshape(real(H_q), [P,M]);
        end
        fit(i).IRF_fit = IRF_fit;
        fit(i).t       = t_vec;
    end

    %% --- FIT: FRF reconstruction ---
    if do_freq_fit
        % Evaluated in the z-domain (z = exp(j*omega*dt)), not at s = jw:
        % lam_pos_v are poles of a discrete-time system (sampled at dt),
        % so the exact partial-fraction form is rational in z. Evaluating
        % at jw treats the discrete residues as continuous ones, which is
        % accurate only when omega*dt is small; for the benchmark (modes up
        % to ~90 Hz, dt = 1/512 s) it is not. With the z-domain evaluation
        % the H2 error against the analytical FRF drops from ~99.8 % to
        % ~25 % and matches a direct (A,B,C) state-space evaluation.
        N_f     = length(f_synth);
        FRF_fit = zeros(P, M, N_f);
        for q = 1 : N_f
            zq  = exp(1j * omega_synth(q) * dt);
            H_q = zeros(n_ch, 1);
            for r = 1 : n_modes
                lr  = lam_pos_v(r);
                H_q = H_q + phi_complex(:,r) ./ (zq - lr) ...
                           + conj(phi_complex(:,r)) ./ (zq - conj(lr));
            end
            FRF_fit(:,:,q) = reshape(H_q, [P,M]);
        end
        fit(i).FRF_fit = FRF_fit;
        fit(i).f       = f_synth;
    end

    %% --- Pack IDENT ---
    IDENT(i).ident       = [fn(:)'; dr(:)'; phi_norm];
    IDENT(i).order       = nn(i);
    IDENT(i).freq_Hz     = fn(:)';
    IDENT(i).zeta        = dr(:)';
    IDENT(i).poles       = poles_out;
    IDENT(i).phi_complex = phi_complex;
    IDENT(i).phi_raw     = phi_raw;
    IDENT(i).phi_norm    = phi_norm;
    IDENT(i).L           = L_out;

end
end   % =====================  END n4sid_fr  ============================


%% =====================================================================
%  LOCAL HELPER: OBLIQUE PROJECTION
% ======================================================================
function O = oblique_projection(Yf, Uf, Wp)
%OBLIQUE_PROJECTION  Projection of Yf along Uf onto Wp (Van Overschee &
%De Moor, 1994/1996). Computed via the Frisch-Waugh-Lovell "partialling
%out" identity: residualise Yf and Wp against Uf, regress the Yf-residual
%on the Wp-residual, then apply the resulting coefficients to the
%original (non-residualised) Wp.
G       = pinv(Uf * Uf.');
Yf_perp = Yf - (Yf * Uf.') * G * Uf;
Wp_perp = Wp - (Wp * Uf.') * G * Uf;
O = (Yf_perp * Wp_perp.') * pinv(Wp_perp * Wp_perp.') * Wp;
end
