function results = modal_identification(data, meta)
% MODAL_IDENTIFICATION  Identification sweep of the numerical case study.
%
%   results = modal_identification(data, meta)
%
%   Identification sweep of the paper (Section 3 of [1]), called by main.m
%   (Section 2). Every excitation (rows of data) and noise condition
%   (columns) is identified by the six methods reported, over the model
%   orders meta.orders (12:2:80):
%
%     N4SID         frequency-domain subspace identification (n4sid_fr.m)
%     DMD           dynamic mode decomposition of the Hankel-embedded IRF
%                   (DMD_id.m)
%     pLSCF         polyreference least-squares complex frequency domain
%                   (pLSCF_id.m)
%     RFP           rational fraction polynomial, orthogonal (RFP_id.m)
%     iLF_Standard  standard improved Loewner Framework (iLF.m, partition
%                   'real')
%     iLF_Complex   complex-valued improved Loewner Framework (iLF.m,
%                   'complex')
%
%   All methods start from the same FRF (DMD from the IRF derived from it).
%   Both iLF variants use the tangential-direction seed meta.ILF_SEED (42).
%   The results feed the stabilisation diagrams (modal_stabilization.m),
%   the noise tracking (modal_noise_tracking.m) and Figures 3, 4 and 6-20
%   of [1].
%   Progress is printed to the Command Window.
%
%   INPUT
%   -----
%   data : struct array [4 x 5] (excitation x noise condition), fields:
%       .FRF  - complex array [n x 1 x Nf], FRF of n outputs and one input
%               (accelerance; n = 6 and Nf = 541 in the stored data)
%       .freq - real vector [Nf], frequency lines (Hz)
%       .irf  - real matrix [n x Nirf], IRF derived from the FRF
%               (Nirf = 4096 in the stored data)
%       .dt   - scalar, sampling interval of the IRF (s)
%   meta : structure, fields:
%       .orders       - real row vector, model orders (12:2:80)
%       .fs           - sampling frequency (Hz)
%       .N4SID_NBLOCK - block rows of n4sid_fr.m
%       .ILF_SEED     - seed of the iLF tangential directions (42)
%       .signalNames  - cell [1 x 4], excitation names
%       .snrLabels    - cell [1 x 5], noise condition labels
%
%   OUTPUT
%   ------
%   results : struct array [4 x 5], same layout as data, fields N4SID, DMD,
%             pLSCF, RFP, iLF_Standard and iLF_Complex; each is a struct
%             array over orders with .order and .ident = [f_n (Hz);
%             zeta (-); mode shape (n rows)], one column per pole
%
%   DEPENDENCIES: hankel_embed.m; n4sid_fr.m, DMD_id.m, pLSCF_id.m,
%                 RFP_id.m (lib/); iLF.m (C-iLF/, fetched by get_cilf.m);
%                 no toolbox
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

orders = meta.orders;
results = struct();
for s = 1:size(data, 1)
    for q = 1:size(data, 2)
        FRF = data(s, q).FRF; freq = data(s, q).freq;
        irf = data(s, q).irf; dt = data(s, q).dt;
        n = size(FRF, 1);

        % N4SID: fed the FRF directly (frequency-domain subspace path)
        id_n4sid = n4sid_fr(FRF, freq, orders, 'fs', meta.fs, 'NBlock', meta.N4SID_NBLOCK, 'Fit', 'none');

        % DMD: Hankel-embedded IRF (raises the achievable order above
        % 2 x n_channels), mode shapes truncated back to the n channels
        dEmbed = ceil(max(orders) / (2 * n)) + 2;
        id_dmd = DMD_id(hankel_embed(irf, dEmbed), dt, orders);
        for kk = 1:numel(id_dmd)
            if ~isempty(id_dmd(kk).ident)
                id_dmd(kk).ident = id_dmd(kk).ident([1, 2, 2 + (1:n)], :);
            end
        end

        % FRF-based polynomial methods
        id_poly = pLSCF_id(FRF, freq, orders);
        id_rfp  = RFP_id(FRF, freq, orders);

        % Standard and complex-valued iLF, same tangential directions
        id_ilfR = iLF(FRF, freq, struct('order', orders, 'partition', 'real',    'seed', meta.ILF_SEED));
        id_ilfC = iLF(FRF, freq, struct('order', orders, 'partition', 'complex', 'seed', meta.ILF_SEED));

        results(s, q).N4SID        = id_n4sid;
        results(s, q).DMD          = id_dmd;
        results(s, q).pLSCF        = id_poly;
        results(s, q).RFP          = id_rfp;
        results(s, q).iLF_Standard = id_ilfR;
        results(s, q).iLF_Complex  = id_ilfC;
        fprintf('Identification done: signal=%s, noise=%s\n', meta.signalNames{s}, meta.snrLabels{q});
    end
end
end
