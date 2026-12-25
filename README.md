# stft_svd

MATLAB code for sharpening a short-time Fourier transform (STFT) with linear prediction. The data in each analysis window is extended in both directions with prediction filters computed from a truncated SVD (the signal subspace), then the longer sequence is transformed.

It goes with this paper:

D. R. Ohm and S. L. Marple Jr., "Acoustic Micro-Signatures: New Extraction Concepts," Asilomar Conference on Signals, Systems and Computers, 2005, pp. 1542-1545. [doi:10.1109/ACSSC.2005.1600025](https://doi.org/10.1109/ACSSC.2005.1600025)

![STFT and extrapolated STFT of a helicopter radar signal](helicopter_gram.png)

## Run it

Run `TFR_STFTsvd.m`. It processes `helicopter.mat` and plots the ordinary STFT and the extrapolated STFT. It works in MATLAB and GNU Octave and needs no toolboxes.

| File | Purpose |
|---|---|
| `TFR_STFTsvd.m` | Demo script; settings are at the top |
| `stft_ss.m` | Extrapolation and spectrum for one window |
| `plot_color_gram_STFTsvd.m` | Time-frequency plot |
| `covar.m`, `perogram_marple.m`, `cabs2.m`, `splitoff.m` | Covariance linear prediction and periodogram routines |

## Choosing the settings

- `sigs`: a complex tone needs one singular value, a real tone needs two.
- `p`: must be at least `sigs`; about 1/8 to 1/3 of the window length is a reasonable start.
- `factor`: 2 to 4. Extrapolation relies on the prediction model, so larger is not always better.

## 2026 revision

- Prediction filter poles outside the unit circle are moved onto it. Before, extrapolated data could grow several times larger than the original.
- The plots use the center time of each window, and the frequency axis is no longer off by up to one bin.
- The demo has no prompts and plots both methods on the same dB scale.
- Input checks were added.
