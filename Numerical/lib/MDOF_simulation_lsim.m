function Result = MDOF_simulation_lsim(M, C, K, f, fs)
% MDOF_SIMULATION_LSIM  Simulate a viscously damped MDoF system with lsim.
%
%   Result = MDOF_simulation_lsim(M, C, K, f, fs)
%
%   Builds the first-order state-space model of M*x'' + C*x' + K*x = f
%   (states [x; x'], output x) and simulates it with lsim at the sampling
%   frequency fs, from rest. Displacement is the model output, velocity is
%   the second half of the state vector and acceleration is the backward
%   difference of the velocity (first sample set to zero). The function
%   also returns the modal parameters of the system: undamped natural
%   frequencies from eig(K, M) sorted in ascending order, mode shapes
%   normalised to unit maximum magnitude, modal damping ratios from the
%   diagonals of the modal mass, damping and stiffness matrices, and the
%   damped natural frequencies fn*sqrt(1 - zeta^2). Called by
%   modal_build_system.m for the numerical benchmark.
%
%   INPUT
%   -----
%   M  : real matrix [n x n], mass matrix (kg in SI units)
%   C  : real matrix [n x n], viscous damping matrix (N*s/m in SI units)
%   K  : real matrix [n x n], stiffness matrix (N/m in SI units)
%   f  : real matrix [n x N] or [N x n], external force at each DoF over
%        N time samples (N in SI units); it is transposed when it has more
%        rows than columns
%   fs : positive scalar, sampling frequency in Hz
%
%   OUTPUT
%   ------
%   Result : structure, fields:
%       .Displacement         - real matrix [n x N], displacement (m in SI)
%       .Velocity             - real matrix [n x N], velocity (m/s in SI)
%       .Acceleration         - real matrix [n x N], acceleration
%                               (m/s^2 in SI)
%       .Parameters.Freq      - real vector [n x 1], damped natural
%                               frequencies in Hz, ascending
%       .Parameters.DampRatio - real vector [n x 1], modal damping ratios
%                               [-]
%       .Parameters.ModeShape - real matrix [n x n], mode shapes (one per
%                               column), unit maximum magnitude
%       .Parameters.Input     - real matrix [n x N], force as simulated
%
%   DEPENDENCIES: Control System Toolbox (ss, lsim)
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
% =========================================================================

    % Ensure force is (n x N)
    if size(f,1) > size(f,2)
        f = f';
    end
    [n, N] = size(f);
    dt = 1/fs;
    t = (0:N-1)' * dt; % Column vector

    % State-space model
    Z = zeros(n); I = eye(n); Minv = inv(M);
    A = [Z, I; -Minv*K, -Minv*C];
    B = [Z; Minv];
    C_out = [I, Z];
    D_out = zeros(n);
    sys = ss(A, B, C_out, D_out);

    % Run lsim directly
    % lsim returns [y, tOut, x]: the state trajectory is the third output,
    % so it is requested explicitly; otherwise x would receive the time
    % vector instead of the states.
    [y, ~, x] = lsim(sys, f', t);

    % Collect displacement and velocity
    u_out = y';             % n x N
    v_out = x(:, n+1:end)'; % n x N

    % Compute acceleration (backward difference)
    a_out = [zeros(n,1), diff(v_out,1,2)] * fs;

    % Modal parameters (sorted and normalized)
    [V, D] = eig(K, M);
    wn = sqrt(real(diag(D)));
    fn =real(wn/(2*pi));
    [~, idx_sort] = sort(fn, 'ascend');
    fn_sorted = fn(idx_sort);
    V_s = V(:, idx_sort);
    V_s = V_s ./ max(abs(V_s), [], 1);
    C_modal = diag(V_s' * C * V_s);
    M_modal = diag(V_s' * M * V_s);
    K_modal = diag(V_s' * K * V_s);
    zeta = C_modal ./ (2*sqrt(K_modal.*M_modal));
    Freq_sorted = fn_sorted .* sqrt(max(0, 1 - zeta.^2)); 

    % Package results
    Result.Displacement = u_out;
    Result.Velocity     = v_out;
    Result.Acceleration = a_out;
    Result.Parameters.Freq      = Freq_sorted(:);
    Result.Parameters.DampRatio = zeta(:);
    Result.Parameters.ModeShape = V_s;
    Result.Parameters.Input     = f;

end
