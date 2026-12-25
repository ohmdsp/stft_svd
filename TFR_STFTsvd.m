% TFR_STFTsvd  Compare the ordinary STFT with the subspace extrapolation STFT.
%
% Author: D. R. Ohm, June 2005. Revised 2026. Runs in MATLAB or GNU Octave
% with no toolboxes.
%
% Needs: stft_ss.m, perogram_marple.m, covar.m, cabs2.m, splitoff.m,
%        plot_color_gram_STFTsvd.m, helicopter.mat
clear; close all

load helicopter.mat              % helicopter (complex samples) and Fs
data = helicopter(:);
Fs   = double(Fs);

n_fft  = 1024;     % frequency bins
n_anal = 64;       % analysis window in samples
n_step = 32;       % step between windows in samples (smaller is smoother, slower)
p      = 8;        % linear prediction order
sigs   = 4;        % singular values to keep
factor = 4;        % length after extrapolation / n_anal
dB     = 45;       % dynamic range to display

n_lines   = floor((length(data) - n_anal)/n_step) + 1;
gram_stft = zeros(n_lines, n_fft);
gram_ss   = zeros(n_lines, n_fft);
ranks     = zeros(n_lines, 1);
for k = 1:n_lines
    x = data((k-1)*n_step + (1:n_anal));
    gram_stft(k,:)   = stft_ss(n_fft, 1, 1/Fs, p, 1, sigs, x).';   % factor 1: plain STFT
    [psd, info]      = stft_ss(n_fft, 1, 1/Fs, p, factor, sigs, x);
    gram_ss(k,:)     = psd.';
    ranks(k)         = info.rank;
end
fprintf('%d windows, SVD solution rejected in %d\n', n_lines, sum(ranks == 0));

t = ((0:n_lines-1)*n_step + (n_anal-1)/2)/Fs;      % center time of each window
plot_color_gram_STFTsvd(gram_stft, t, data, Fs, dB, 'STFT');
plot_color_gram_STFTsvd(gram_ss,   t, data, Fs, dB, 'STFT with signal subspace extrapolation');
