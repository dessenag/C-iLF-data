function [id, model, recon] = DMD_id(Y, dt, nn)
% DMD_ID  Time-domain modal identification by Dynamic Mode Decomposition.
%
%   [id, model, recon] = DMD_id(Y, dt, nn)
%
%   Computes the modal properties and the DMD model matrices of a linear
%   time-invariant system from time-domain response data by Dynamic Mode
%   Decomposition [2], [4], [5]. The snapshot matrices use time-shifted
%   augmentation ([2], Eqs. 20-21) to handle the standing waves typical of
%   structural vibration; the SVD of the snapshot matrix is computed once
%   and truncated to each requested order. Unstable poles (Re > 0) are
%   reflected into the left half-plane, and one pole per conjugate pair is
%   kept, as in iLF.m, whose output format this function follows. The
%   model order nn controls the number of poles as in the iLF; supplying
%   nn as a vector of orders gives a rank stabilisation diagram [3].
%
%   Assumptions: the system is linear and time-invariant; Y is free-decay
%   or impulse-response data (forced-response data, e.g. a step response,
%   may add a spurious mode near 0 Hz from the static component); the
%   sampling interval dt is uniform; the record spans at least several
%   periods of the lowest mode of interest. The method is output-only and
%   time-domain, so no knowledge of the excitation is needed, unlike the
%   iLF, which works on FRFs (input-output, frequency domain).
%
%   Please cite the works under REFERENCES when using this program.
%
%   INPUT
%   -----
%   Y     : real matrix [m x N] or [N x m], response of m sensors over N
%           time samples (N >= 4); the longer dimension is taken as time.
%           Any response unit (the unit carries over to recon.Y_recon).
%   dt    : positive scalar, sampling time step in s
%   nn    : positive integer scalar or vector, DMD model order(s) k; each
%           order is capped at min(2m, N-2), the number of SVD components
%           of the augmented snapshot matrix, and yields floor(k/2) modes
%           (one per conjugate pair)
%
%   OUTPUT
%   ------
%   id    : struct array [1 x numel(nn)], one element per order, in
%           ascending order of nn, fields:
%       .ident  - real matrix [(2 + m) x n_modes]: row 1 natural
%                 frequencies in Hz, row 2 damping ratios [-], rows 3:end
%                 mode shapes normalised to unit maximum magnitude, real
%                 with sign from the phase relative to sensor 1
%       .order  - integer, DMD order k used
%   model : struct array [1 x numel(nn)], same indexing as id, fields:
%       .Atilde - complex matrix [k x k], reduced dynamics matrix
%       .Phi    - complex matrix [m x k], physical DMD modes, sorted by
%                 frequency
%       .mu     - complex vector [k x 1], discrete-time DMD eigenvalues
%                 (dimensionless), sorted by frequency
%       .si     - complex vector [k x 1], continuous-time eigenvalues in
%                 rad/s, sorted by frequency
%   recon : struct array [1 x numel(nn)], same indexing as id, field:
%       .Y_recon - real matrix [m x N], reconstructed response, same unit
%                  as Y
%
%   DEPENDENCIES: none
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
%     [2] A. Saito and T. Kuno, "Data-driven experimental modal analysis
%         by Dynamic Mode Decomposition," Journal of Sound and Vibration,
%         vol. 481, p. 115434, 2020, doi: 10.1016/j.jsv.2020.115434.
%     [3] C. Wu, Z. Yang, and S. He, "Efficient modal parameter
%         identification using DMD-DBSCAN and rank stabilization
%         diagrams," Aerospace Science and Technology, vol. 161,
%         p. 110112, 2025, doi: 10.1016/j.ast.2025.110112.
%     [4] J. H. Tu, C. W. Rowley, D. M. Luchtenburg, S. L. Brunton, and
%         J. N. Kutz, "On dynamic mode decomposition: theory and
%         applications," Journal of Computational Dynamics, vol. 1, no. 2,
%         pp. 391-421, 2014.
%     [5] P. J. Schmid, "Dynamic mode decomposition of numerical and
%         experimental data," Journal of Fluid Mechanics, vol. 656,
%         pp. 5-28, 2010.
% =========================================================================
%% Verify input dimensions
if max(size(size(Y))) > 2
    error('Y must be a 2-D matrix (sensors x time samples).')
end

% Orient so that rows = sensors, columns = time samples
if size(Y, 1) > size(Y, 2)
    Y = Y.';
end

[m, N] = size(Y);

if N < 4
    error('Insufficient time samples. At least 4 are required.')
end

if isempty(nn) || any(nn < 1)
    error('Model order nn must contain positive integers.')
end

%% Construct augmented snapshot matrices
% Time-shifted augmentation to handle standing waves in structural
% vibration (Saito and Kuno, 2020, Eqs. 20--21):
%   X = [x_1, ..., x_{N-2}; x_2, ..., x_{N-1}]   (2m x N-2)
%   Y = [x_2, ..., x_{N-1}; x_3, ..., x_N]        (2m x N-2)
X_snap = [Y(:, 1:N-2); Y(:, 2:N-1)];
Y_snap = [Y(:, 2:N-1); Y(:, 3:N)];

%% SVD of the snapshot matrix X (computed once)
[U, Sigma, V] = svd(X_snap, 'econ');

%% Iterate over requested model orders
iter_array = sort(nn, 'descend');
r_iter = 1:length(iter_array);

for ij = r_iter
    k = iter_array(ij);
    k = min(k, size(U, 2));  % cap at available rank

    % Truncate SVD to order k
    Uk = U(:, 1:k);
    Sk = Sigma(1:k, 1:k);
    Vk = V(:, 1:k);

    % Reduced dynamics matrix projected onto the POD basis
    % (Saito and Kuno, 2020, Eq. 5; Schmid, 2010)
    Atilde = Uk' * Y_snap * Vk / Sk;

    % Eigendecomposition of the reduced dynamics
    [W, D] = eig(Atilde);
    mu = diag(D);  % discrete-time DMD eigenvalues

    % Continuous-time eigenvalues (Saito and Kuno, 2020, Eq. 16)
    si = log(mu) / dt;

    % DMD modes (projected definition, Eq. 7 in [2])
    % The augmented modes have 2m rows; the first m rows correspond
    % to the physical mode shapes (cf. ITD, Sec. 2.2 in [2])
    Phi_aug  = Uk * W;
    Phi_phys = Phi_aug(1:m, :);

    % --- Stabilise unstable poles (as in iLF) ---
    idx_unstable = real(si) > 0;
    if any(idx_unstable)
        si(idx_unstable) = -real(si(idx_unstable)) + ...
                            1j * imag(si(idx_unstable));
        mu(idx_unstable) = exp(si(idx_unstable) * dt);
    end

    % --- Reconstruct the response before sorting ---
    % y(t_j) = real( Phi * diag(b) * exp(si * t_j) )
    % Phi_phys and si are in the same (unsorted) order here.
    b = Phi_phys \ Y(:, 1);
    t_vec = (0:N-1) * dt;
    Y_recon = zeros(m, N);
    for kk = 1:N
        Y_recon(:, kk) = real( ...
            Phi_phys * (b .* exp(si * t_vec(kk))));
    end

    % --- Sort and assemble output ---
    % Natural frequencies and damping ratios
    % (Saito and Kuno, 2020, Eqs. 18--19; converted to Hz)
    w = abs(si) / (2 * pi);              % [Hz]
    z = -real(si) ./ abs(si);            % [-]

    % Sort by frequency (ascending)
    [w, Id] = sort(w);
    z       = z(Id);
    PHI     = Phi_phys(:, Id);

    % Normalise mode shapes (same convention as iLF)
    mod_val = abs(PHI);
    mod_val = mod_val ./ max(mod_val, [], 1);
    ph  = angle(PHI);
    ph1 = ph - ph(1, :);  % phase relative to the first sensor

    % Assemble result matrix, frequencies in Hz
    DUMMY = [w.'; z.'; mod_val .* sign(cos(ph1))];

    % Keep one mode per conjugate pair (every 2nd, as in iLF)
    index = sort(r_iter, 'descend');
    id(index(ij)).ident = DUMMY(:, 2:2:size(DUMMY, 2));
    id(index(ij)).order = k;

    % Arrange output of the DMD model matrices (sorted)
    model(index(ij)).Atilde = Atilde;
    model(index(ij)).Phi    = PHI;
    model(index(ij)).mu     = mu(Id);
    model(index(ij)).si     = si(Id);

    % Store reconstruction
    recon(index(ij)).Y_recon = Y_recon;
end

end
