function S = modal_build_system(seed)
% MODAL_BUILD_SYSTEM  Build the 6-DoF numerical benchmark and its responses.
%
%   S = modal_build_system
%   S = modal_build_system(seed)
%
%   Defines the 6-DoF numerical benchmark of Section 3 of [1] in one place:
%   builds the mass, stiffness and damping matrices, the analytical
%   baseline modal properties (Table 1 of [1]), the four excitation signals
%   (60 s at 512 Hz) and the time-domain responses, plus the shared
%   benchmark constants (noise levels, model-order sweep, seeds). Called by
%   modal_simulate_data.m when main.m is run with DATA = 'simulate'.
%
%   System: fixed-free shear (mass-spring-damper) chain,
%     ground --k1-- m1 --k2-- m2 -- ... --k6-- m6,
%   excited by a point force at DoF 1 (through the compliant mount spring
%   k1), outputs = 6 absolute accelerations. Nominal stiffnesses
%   k = [100 135 82 155 93 120] N/m are uniformly rescaled by
%   alpha_scale = (90 Hz / f6_nominal)^2 = 7630.6278, so that the highest
%   natural frequency is exactly 90 Hz and all six lie within (0,100) Hz.
%   Rayleigh damping keeps every damping ratio within [0.8 %, 7 %].
%
%   INPUT
%   -----
%   seed : (optional) integer, seeds the random generator
%          (rng(seed, 'twister')) before the random and pink-noise inputs
%          are generated; omitted or empty leaves the generator as it is.
%          modal_simulate_data calls it with seed 1 for SEED = 'paper';
%          the FRFs used in the paper are stored in data/benchmark_data.mat.
%
%   OUTPUT
%   ------
%   S : structure, fields:
%       .n             - number of DoFs (6)
%       .fs            - sampling frequency, 512 Hz
%       .T             - record length, 60 s
%       .N             - number of samples (T*fs)
%       .dt            - sampling interval (s)
%       .t             - real row vector [1 x N], time (s)
%       .F_ref         - reference force amplitude, 5 N
%       .M, .C, .K     - real matrices [6 x 6], mass (kg), damping (N s/m)
%                        and stiffness (N/m)
%       .alphaR        - Rayleigh mass coefficient (1/s)
%       .betaR         - Rayleigh stiffness coefficient (s)
%       .m_nom         - real row vector [1 x 6], masses (kg)
%       .k             - real row vector [1 x 6], spring stiffnesses (N/m)
%       .alpha_scale   - stiffness scale factor (-)
%       .fn_true       - real vector [6 x 1], natural frequencies (Hz)
%       .zeta_true     - real vector [6 x 1], damping ratios (-)
%       .Phi_norm_true - real matrix [6 x 6], mode shapes (columns),
%                        unit maximum amplitude
%       .signalNames   - cell [1 x 4], {'Impulse', 'Random', 'Sine', 'Pink'}
%       .x_raw         - cell [1 x 4] of real row vectors [1 x N], input
%                        force (N)
%       .a_raw         - cell [1 x 4] of real matrices [6 x N], absolute
%                        accelerations (m/s^2)
%       .snrValues     - real row vector [1 x 5], SNR (dB), Inf = noise-free
%       .snrLabels     - cell [1 x 5], noise condition labels
%       .orders        - model orders, 12:2:80
%       .fixedOrder    - order used for cross-method comparison (12)
%       .ILF_SEED      - seed of the iLF tangential directions (42)
%       .nIRFmax       - IRF length kept by modal_simulate_data.m, 4096
%                        samples
%       .N4SID_NBLOCK  - block rows of n4sid_fr.m (20)
%   The stiffnesses, natural frequencies and damping ratios are also
%   printed to the Command Window.
%
%   DEPENDENCIES: bandlimited_wgn.m, pink_noise.m, MDOF_simulation_lsim.m
%                 (lib/); Control System Toolbox (ss, lsim in
%                 MDOF_simulation_lsim.m); Signal Processing Toolbox (chirp)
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

if nargin >= 1 && ~isempty(seed)
    rng(seed, 'twister');
end

%% =====================================================================
%  SYSTEM  (M, K, then Rayleigh C below)
% ======================================================================
n = 6;

% --- Masses
m_nom = [10 12 9 14 8 11];               % [kg]
M = diag(m_nom);

% --- Stiffnesses: nominal tridiagonal fixed-free chain (k1 grounds m1),
%     then a uniform rescale pins mode 6 at exactly 90 Hz.
k_nom = [100 135 82 155 93 120];         % [N/m] nominal values
K0 = zeros(n);
for i = 1:n
    K0(i, i) = K0(i, i) + k_nom(i);      % spring i grounds/precedes mass i
    if i < n
        K0(i, i)         = K0(i, i) + k_nom(i + 1);
        K0(i, i + 1)     = -k_nom(i + 1);
        K0(i + 1, i)     = -k_nom(i + 1);
    end
end

f0_nom      = sqrt(sort(real(eig(K0, M)))) / (2 * pi);   % nominal fn [Hz]
alpha_scale = (90 / f0_nom(end))^2;      % = 7630.6278 (mode 6 -> 90 Hz)
k = alpha_scale * k_nom;                 % per-spring stiffness [N/m]
K = alpha_scale * K0;

% --- Baseline analytical modal properties
[Phi0, D0] = eig(K, M);
wn = sqrt(real(diag(D0)));
[wn, sortIdx] = sort(wn);
Phi0 = Phi0(:, sortIdx);
fn_true = wn / (2 * pi);                 % Hz

assert(all(fn_true > 0) && all(fn_true < 100), ...
    'Natural frequencies must lie strictly within (0,100) Hz.');

% --- Rayleigh damping C = alphaR*M + betaR*K, closed-form two-point
%     calibration anchored at the lowest/highest modes, scaled so the
%     interior (convex) dip in zeta(w) just touches the lower bound.
zetaLo = 0.008;   % 0.8 %
zetaHi = 0.07;    % 7.0 %

w1 = wn(1); w6 = wn(end);
betaR_ref  = 2 / (w1 + w6);
alphaR_ref = 2 * w1 * w6 / (w1 + w6);
zetaShape  = 0.5 * (alphaR_ref ./ wn + betaR_ref .* wn);   % zeta at z0_ref=1

z0 = zetaLo / min(zetaShape);             % lift interior dip to exactly zetaLo
if z0 * max(zetaShape) > zetaHi
    warning('modal_build_system:RayleighBounds', ...
        ['Two-point Rayleigh calibration cannot satisfy both damping bounds ', ...
         'simultaneously for this frequency spread; clamping to zetaHi.']);
    z0 = zetaHi / max(zetaShape);
end

alphaR = z0 * alphaR_ref;
betaR  = z0 * betaR_ref;
zeta_true = 0.5 * (alphaR ./ wn + betaR .* wn);

assert(all(zeta_true >= zetaLo - 1e-9) && all(zeta_true <= zetaHi + 1e-9), ...
    'Rayleigh damping ratios must land within [0.8%%, 7%%].');

C = alphaR * M + betaR * K;

% --- Mass-normalise then unit-max normalise mode shapes (same convention as
%     the identified methods) for fair MAC comparison downstream
Phi_mn = zeros(n);
for i = 1:n
    Phi_mn(:, i) = Phi0(:, i) / sqrt(Phi0(:, i)' * M * Phi0(:, i));
end
modv  = abs(Phi_mn) ./ max(abs(Phi_mn), [], 1);
ph1   = angle(Phi_mn) - angle(Phi_mn(1, :));
Phi_norm_true = modv .* sign(cos(ph1));

%% =====================================================================
%  INPUT SIGNALS  (60 s @ fs = 512 Hz, reference amplitude 5 N)
% ======================================================================
fs = 512;
T  = 60;
N  = round(T * fs);
dt = 1 / fs;
t  = (0:N - 1) * dt;                     % row vector, 1 x N
F_ref = 5;                               % [N] reference amplitude

signalNames = {'Impulse', 'Random', 'Sine', 'Pink'};
nSig = numel(signalNames);

x_raw = cell(1, nSig);

% a) Impulse: single-sample 5 N spike (impact-hammer peak-force convention)
x_imp = zeros(1, N);
x_imp(2) = F_ref;
x_raw{1} = x_imp;

% b) Broadband random, band-limited 0-120 Hz, 5 N RMS
x_raw{2} = bandlimited_wgn(T, fs, F_ref, 1, 0, 120);

% c) Sine sweep, linear chirp 0-120 Hz over 60 s, rescaled to 5 N RMS
x_sine0 = chirp(t, 0, T, 120, 'linear');
x_raw{3} = x_sine0 * F_ref / rms(x_sine0);

% d) Pink (1/f) noise, 5 N RMS
x_raw{4} = pink_noise(T, fs, F_ref, 1);

%% =====================================================================
%  TIME-DOMAIN SIMULATION  (point force at DoF 1, absolute acceleration out)
% ======================================================================
a_raw = cell(1, nSig);
for s = 1:nSig
    f_in = zeros(n, N);
    f_in(1, :) = x_raw{s};
    Result = MDOF_simulation_lsim(M, C, K, f_in, fs);
    a_raw{s} = Result.Acceleration;      % 6 x N
end

%% =====================================================================
%  SHARED BENCHMARK CONSTANTS
% ======================================================================
snrValues = [Inf, 60, 40, 25, 10];
snrLabels = {'NoNoise', 'SNR60dB', 'SNR40dB', 'SNR25dB', 'SNR10dB'};

% Step of 2: physical poles occur as complex-conjugate pairs, so each model
% order adds one pair; odd orders would only add an unpaired pole.
orders = 12:2:80;
fixedOrder = 12;   % the "true" order (2 x 6 modes), used for cross-method
                   % comparison tables/plots downstream.
ILF_SEED = 42;

% IRF window length for DMD, the time-domain method, whose IRF is derived
% from the FRF (N4SID works on the FRF directly). It keeps the per-order
% cost of DMD tractable and is long enough for the lowest, lightly damped
% mode to settle: 4096 samples (8 s at fs = 512 Hz) exceed the ~5.8 s
% (2954 samples) needed by the 10.6 Hz, zeta = 1.3 % mode.
nIRFmax = 4096;

% n4sid_fr's default block-row count NBlock = max(orders)+4, which blows up
% the internal Hankel/oblique-projection matrices (P*NBlock rows) and makes
% a single call impractically slow. The only hard requirement is
% NBlock*P >= max(orders); a much smaller value with modest margin keeps
% N4SID both valid and fast.
N4SID_NBLOCK = max(20, ceil(max(orders) / n) + 3);

%% =====================================================================
%  PACK OUTPUT
% ======================================================================
S.n = n; S.fs = fs; S.T = T; S.N = N; S.dt = dt; S.t = t; S.F_ref = F_ref;
S.M = M; S.C = C; S.K = K; S.alphaR = alphaR; S.betaR = betaR;
S.m_nom = m_nom; S.k = k; S.alpha_scale = alpha_scale;
S.fn_true = fn_true; S.zeta_true = zeta_true; S.Phi_norm_true = Phi_norm_true;
S.signalNames = signalNames; S.x_raw = x_raw; S.a_raw = a_raw;
S.snrValues = snrValues; S.snrLabels = snrLabels;
S.orders = orders; S.fixedOrder = fixedOrder; S.ILF_SEED = ILF_SEED;
S.nIRFmax = nIRFmax; S.N4SID_NBLOCK = N4SID_NBLOCK;

fprintf('Per-spring stiffness k1..k6  [N/m]: %s\n', mat2str(k, 8));
fprintf('Baseline natural frequencies [Hz]: %s\n', mat2str(fn_true.', 4));
fprintf('Baseline damping ratios       [-]: %s\n', mat2str(zeta_true.', 4));
end
