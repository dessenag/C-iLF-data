function print_tables(baseline, timing, meta)
% PRINT_TABLES  Print Tables 1 and 2 of the paper to the Command Window.
%
%   print_tables(baseline)
%   print_tables(baseline, timing, meta)
%
%   Prints Table 1 of [1] (analytical modal parameters of the 6-DoF
%   benchmark) and, when timing is not empty, Table 2 (median wall-clock
%   time of the complete 35-order sweep per method and excitation,
%   noise-free). Called by main.m (step 6), with timing = [] unless
%   RUN_TIMING is true.
%
%   INPUT
%   -----
%   baseline : structure, fields .fn_true (vector [6 x 1], natural
%              frequencies, Hz) and .zeta_true (vector [6 x 1], damping
%              ratios, -; printed in %)
%   timing   : (optional) struct array [1 x nSignals] from modal_timing,
%              fields N4SID, DMD, pLSCF, RFP, iLF_Standard, iLF_Complex,
%              each [1 x nReps] times in s; [] or omitted skips Table 2
%   meta     : structure, fields .orders (model orders) and .signalNames
%              (cell array of char); needed only for Table 2
%
%   OUTPUT
%   ------
%   (none returned)
%   Command Window: Table 1 and, if timing is given, Table 2 (median times
%   in s). No file is written.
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

fprintf('\nTable 1 - Analytical modal parameters of the 6-DoF benchmark\n');
fprintf('  Mode      %s\n', sprintf('%9d', 1:numel(baseline.fn_true)));
fprintf('  f_n [Hz]  %s\n', sprintf('%9.2f', baseline.fn_true));
fprintf('  zeta [%%]  %s\n', sprintf('%9.3f', 100 * baseline.zeta_true));

if nargin < 2 || isempty(timing), return; end
fields = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'iLF_Standard', 'iLF_Complex'};
labels = {'N4SID', 'DMD', 'pLSCF', 'RFP', 'Standard iLF', 'Complex-valued iLF'};
fprintf('\nTable 2 - Median time of the %d-order sweep [s] (%d repetitions)\n', ...
    numel(meta.orders), numel(timing(1).(fields{1})));
fprintf('  %-20s%s\n', 'Method', sprintf('%11s', meta.signalNames{:}));
for m = 1:numel(fields)
    t = arrayfun(@(s) median(timing(s).(fields{m})), 1:numel(timing));
    fprintf('  %-20s%s\n', labels{m}, sprintf('%11.2f', t));
end
end
