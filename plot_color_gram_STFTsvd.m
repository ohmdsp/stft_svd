function fig = plot_color_gram_STFTsvd(gram, t, data, Fs, dB_range, titletext)
% PLOT_COLOR_GRAM_STFTSVD  Time-frequency gram with waveform and spectrum.
%
%   fig = plot_color_gram_STFTsvd(gram, t, data, Fs, dB_range, titletext)
%
%   gram       power values, one row per analysis window and one column per
%              frequency bin from -Fs/2 to Fs/2 - Fs/n_cols
%   t          center time of each window in seconds
%   data       the original samples, real or complex
%   Fs         sample rate in Hz
%   dB_range   dynamic range to display in dB, for example 45
%   titletext  plot title
%
% Author: D. R. Ohm, Sept. 2004. Revised 2026.

data   = data(:);
n_cols = size(gram, 2);
f      = (-n_cols/2 : n_cols/2-1)*Fs/n_cols;
if isreal(data)                                  % real data: positive side only
    keep = f >= 0;
    f    = f(keep);
    gram = gram(:,keep);
end
if Fs >= 2000, scale = 1e3; unit = 'kHz'; else, scale = 1; unit = 'Hz'; end
flim = [f(1) f(end)]/scale;
tlim = [0 length(data)/Fs]*1e3;

log_gram = max(10*log10(gram/max(gram(:)) + realmin), -dB_range);

fig = figure('Color','w','Position',[50 50 820 720]);

axes('Position',[.24 .27 .62 .66]);
imagesc(f/scale, t*1e3, log_gram, [-dB_range 0]);
set(gca,'YDir','reverse','XLim',flim,'YLim',tlim,'TickDir','out');
colormap(jet(256));
ylabel('Window center time (ms)');
title(titletext);
h = colorbar('Position',[.89 .27 .025 .66]);
ylabel(h,'dB');

axes('Position',[.05 .27 .10 .66]);              % waveform (real part)
plot(real(data), (0:length(data)-1)/Fs*1e3, 'k');
set(gca,'YDir','reverse','YLim',tlim,'XTick',[],'YTickLabel',[]);
xlabel('Waveform');

axes('Position',[.24 .08 .62 .13]);              % spectrum of the whole record
n_fft = 2^nextpow2(length(data));
psd   = perogram_marple(n_fft, 1, 0, length(data), 1/Fs, data);
fl    = (-n_fft/2 : n_fft/2-1)*Fs/n_fft;
plot(fl/scale, max(10*log10(psd/max(psd) + realmin), -dB_range), 'k');
set(gca,'XLim',flim,'YLim',[-dB_range 3]);
xlabel(['Frequency (' unit ')']);
ylabel('dB');
end
