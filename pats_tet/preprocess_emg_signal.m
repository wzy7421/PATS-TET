function [signalOut, info] = preprocess_emg_signal(signalIn, fs, opts)
%PREPROCESS_EMG_SIGNAL Sampling-rate-compatible preprocessing for sEMG.
%
% The function applies optional 50 Hz notch filtering, dataset-specific
% band-pass filtering, de-biasing and z-score normalization.

if nargin < 3 || isempty(opts)
    opts = default_pats_tet_options(fs);
end

signalOut = signalIn(:);
signalOut = fillmissing(signalOut, 'linear', 'EndValues', 'nearest');
signalOut = signalOut - mean(signalOut(isfinite(signalOut)));

if opts.notchHz > 0
    notchBand = [opts.notchHz - opts.notchWidthHz, opts.notchHz + opts.notchWidthHz];
    if notchBand(2) < fs / 2
        signalOut = butter_filt_stabilized(signalOut, notchBand, fs, 'stop', opts.useFiltFilt, 2);
    end
end

band = opts.bandpassHz;
if band(2) >= fs / 2
    band(2) = 0.90 * fs / 2;
end
if band(1) <= 0 || band(2) <= band(1)
    error('Invalid band-pass setting [%g %g] Hz for fs=%g Hz.', band(1), band(2), fs);
end

signalOut = butter_filt_stabilized(signalOut, band, fs, 'bandpass', opts.useFiltFilt, opts.filterOrder);
sigma = std(signalOut(isfinite(signalOut)));
if sigma > opts.eps
    signalOut = signalOut ./ sigma;
end

info = struct();
info.fs = fs;
info.bandpassHz = band;
info.notchHz = opts.notchHz;
info.windowSamples = opts.windowSamples;
info.windowOverlap = opts.windowOverlap;
end
