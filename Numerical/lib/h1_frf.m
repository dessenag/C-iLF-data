function [frf, freqs] = h1_frf(input_signal_array, output_signal_array, fs, window, segment_length, overlap, method)
% H1_FRF  H1 estimate of the FRF matrix from input and output time series.
%
%   [frf, freqs] = h1_frf(input_signal_array, output_signal_array, fs)
%   [frf, freqs] = h1_frf(input_signal_array, output_signal_array, fs, ...
%                         window)
%   [frf, freqs] = h1_frf(input_signal_array, output_signal_array, fs, ...
%                         window, segment_length)
%   [frf, freqs] = h1_frf(input_signal_array, output_signal_array, fs, ...
%                         window, segment_length, overlap)
%   [frf, freqs] = h1_frf(input_signal_array, output_signal_array, fs, ...
%                         window, segment_length, overlap, method)
%
%   Computes the H1 FRF estimate of a SISO, SIMO or MIMO system from
%   segment-averaged auto- and cross-spectra, by one of three methods:
%     'vectorised' - STFT of all channels at once; at each frequency line
%                    the cross-spectral matrix Sxy (cross-spectrum
%                    E[conj(X)*Y]) and the input auto-spectral matrix Sxx
%                    are averaged over the segments and H1 = Sxy/Sxx is
%                    solved as a block least-squares problem (eps added
%                    for regularisation). If this fails, a warning is
%                    issued and the 'stft' method is used.
%     'stft'       - per input-output pair, with stft, or with
%                    spectrogram if the first stft call fails
%     'welch'      - per input-output pair, with pwelch and cpsd
%   The window is built by the local function window_function. Used by
%   modal_simulate_data.m for the random and pink-noise excitations.
%
%   INPUT
%   -----
%   input_signal_array  : real matrix [n_input x N] or [N x n_input],
%                         input time series (N in the benchmark); the
%                         longer dimension is taken as time
%   output_signal_array : real matrix [n_output x N] or [N x n_output],
%                         output time series (m/s^2 in the benchmark);
%                         the longer dimension is taken as time
%   fs                  : positive scalar, sampling frequency in Hz
%   window              : (optional) char, window type: 'hann' or
%                         'hanning', 'hamming', 'blackman' (periodic),
%                         'rect', 'bartlett'                (def: 'hann')
%   segment_length      : (optional) positive integer, segment and FFT
%                         length in samples                 (def: 256)
%   overlap             : (optional) non-negative integer, segment
%                         overlap in samples  (def: floor(segment_length/2))
%   method              : (optional) char, 'vectorised', 'stft' or
%                         'welch'                     (def: 'vectorised')
%
%   OUTPUT
%   ------
%   frf   : complex array [n_output x n_input x n_freq], H1 FRF estimate,
%           output unit per input unit ((m/s^2)/N in the benchmark)
%   freqs : real vector [n_freq x 1], one-sided frequency lines in Hz
%
%   DEPENDENCIES: Signal Processing Toolbox (stft, spectrogram, pwelch,
%                 cpsd, hann, hamming, blackman, rectwin, bartlett)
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

% --- Parse inputs and set defaults ---
if nargin < 4 || isempty(window),       window = 'hann';         end
if nargin < 5 || isempty(segment_length), segment_length = 256;  end
if nargin < 6 || isempty(overlap),      overlap = floor(segment_length/2); end
if nargin < 7 || isempty(method),       method = 'vectorised';   end

% --- Handle signal dimensions (always use N x n_channel) ---
[Nin, Din] = size(input_signal_array);
[Nout, Dout] = size(output_signal_array);

if Nin < Din,  input_signal_array  = input_signal_array.';  end
if Nout < Dout, output_signal_array = output_signal_array.'; end

[N, n_input] = size(input_signal_array);
[~, n_output] = size(output_signal_array);

win_vec = window_function(window, segment_length);

switch lower(method)
    case 'vectorised'
        try
            [S_in, f_stft, ~] = stft(input_signal_array, fs, ...
                'Window', win_vec, 'OverlapLength', overlap, ...
                'FFTLength', segment_length, 'FrequencyRange','onesided');
            [S_out, ~, ~] = stft(output_signal_array, fs, ...
                'Window', win_vec, 'OverlapLength', overlap, ...
                'FFTLength', segment_length, 'FrequencyRange','onesided');
            % S_in: (n_freq x n_win x n_input), S_out: (n_freq x n_win x n_output)
            n_freq = size(S_in,1); n_win = size(S_in,2);
            % Compute cross and auto spectra (vectorised)
            Sxy = zeros(n_freq, n_output, n_input);
            Sxx = zeros(n_freq, n_input, n_input);
            for f = 1:n_freq
                X = squeeze(S_in(f,:,:));    % (n_win, n_input) or (n_win,) if n_input==1
                if isvector(X), X = reshape(X, [], n_input); end
                Y = squeeze(S_out(f,:,:));   % (n_win, n_output) or (n_win,) if n_output==1
                if isvector(Y), Y = reshape(Y, [], n_output); end
                % H1 cross-spectrum is E[conj(X)*Y], not E[conj(Y)*X]:
                % (Y')*X computes the latter, which returns conj(true FRF)
                % after division by the (real) auto-spectrum below and
                % time-reverses the IRF derived from this FRF (wraparound
                % ringing at the far end of the window, independent of
                % segment length and overlap).
                Sxy(f,:,:) = conj((Y') * X) / n_win;  % (n_output, n_input)
                Sxx(f,:,:) = (X') * X / n_win;  % (n_input, n_input)
            end
            % Solve block least squares
            frf = zeros(n_output, n_input, n_freq);
            for f = 1:n_freq
                Sxx_f = squeeze(Sxx(f,:,:));
                Sxy_f = squeeze(Sxy(f,:,:));
                if n_input == 1
                    % SISO/SIMO
                    frf(:,1,f) = Sxy_f ./ (Sxx_f + eps);
                else
                    % General MIMO
                    frf(:,:,f) = Sxy_f / (Sxx_f + eps*eye(n_input));
                end
            end
            freqs = f_stft(:);
            return; % Success, do not fall back

        catch ME
            warning('Vectorised STFT failed (%s), falling back to STFT-per-channel.', ME.message);
            % Explicit fallback call
            [frf, freqs] = h1_frf(input_signal_array, output_signal_array, fs, window, segment_length, overlap, 'stft');
            return
        end

    case 'stft'
        % Per-channel (non-vectorised) STFT/spectrogram approach
        use_spectrogram = false;
        try
            [~, f, ~, ~] = stft(input_signal_array(:,1), fs, ...
                'Window', win_vec, 'OverlapLength', overlap, ...
                'FFTLength', segment_length, 'FrequencyRange','onesided');
        catch
            use_spectrogram = true;
            [~, f, ~] = spectrogram(input_signal_array(:,1), win_vec, overlap, segment_length, fs, 'yaxis');
        end
        n_freq = length(f);
        frf = zeros(n_output, n_input, n_freq);
        for i_in = 1:n_input
            if use_spectrogram
                [S_in, ~, ~] = spectrogram(input_signal_array(:,i_in), win_vec, overlap, segment_length, fs, 'yaxis');
            else
                [~, ~, ~, S_in] = stft(input_signal_array(:,i_in), fs, 'Window', win_vec, ...
                    'OverlapLength', overlap, 'FFTLength', segment_length, 'FrequencyRange','onesided');
            end
            Sxx = mean(S_in .* conj(S_in), 2); % auto-spectrum
            for i_out = 1:n_output
                if use_spectrogram
                    [S_out, ~, ~] = spectrogram(output_signal_array(:,i_out), win_vec, overlap, segment_length, fs, 'yaxis');
                else
                    [~, ~, ~, S_out] = stft(output_signal_array(:,i_out), fs, 'Window', win_vec, ...
                        'OverlapLength', overlap, 'FFTLength', segment_length, 'FrequencyRange','onesided');
                end
                % H1 cross-spectrum is E[conj(X)*Y]; see the 'vectorised'
                % case above.
                Sxy = mean(conj(S_in) .* S_out, 2); % cross-spectrum
                frf(i_out, i_in, :) = Sxy ./ (Sxx + eps);
            end
        end
        freqs = f(:);
        return

    case 'welch'
        % Per-channel Welch/cpsd approach
        [~, f] = pwelch(input_signal_array(:,1), win_vec, overlap, segment_length, fs, 'onesided');
        n_freq = length(f);
        frf = zeros(n_output, n_input, n_freq);
        for i_in = 1:n_input
            [Gxx, ~] = pwelch(input_signal_array(:,i_in), win_vec, overlap, segment_length, fs, 'onesided');
            for i_out = 1:n_output
                [Gxy, ~] = cpsd(input_signal_array(:,i_in), output_signal_array(:,i_out), win_vec, overlap, segment_length, fs, 'onesided');
                frf(i_out, i_in, :) = Gxy ./ (Gxx + eps);
            end
        end
        freqs = f(:);
        return

    otherwise
        error('Unknown FRF computation method: %s', method);
end

end

function w = window_function(name, n)
    switch lower(name)
        case {'hann', 'hanning'}
            w = hann(n, 'periodic');
        case 'hamming'
            w = hamming(n, 'periodic');
        case 'blackman'
            w = blackman(n, 'periodic');
        case 'rect'
            w = rectwin(n);
        case 'bartlett'
            w = bartlett(n);
        otherwise
            error('Unknown window type: %s', name);
    end
end
