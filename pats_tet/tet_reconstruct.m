function [reconstructed, tetInfo] = tet_reconstruct(signalIn, fs, rPeaks, opts)
%TET_RECONSTRUCT Transient Extraction Transform reconstruction.
%
% The slow component is estimated by one cardiac-cycle median smoothing.
% The fast component is reconstructed in overlapping FFT frames using a
% weight derived from local kurtosis and Renyi entropy (q = 2 by default).

if nargin < 4 || isempty(opts)
    opts = default_pats_tet_options(fs);
end

signalIn = signalIn(:);
rIdx = normalize_rpeaks_local(rPeaks);
if numel(rIdx) >= 2
    slowWin = max(3, round(median(diff(rIdx))));
else
    slowWin = max(3, round(0.8 * fs));
end
if mod(slowWin, 2) == 0
    slowWin = slowWin + 1;
end

slow = movmedian(signalIn, slowWin);
fast = signalIn - slow;

winLen = min(opts.tet.windowSamples, numel(fast));
if mod(winLen, 2) == 1
    winLen = winLen + 1;
end
hop = max(1, round(winLen * (1 - opts.tet.overlap)));
nfft = max(opts.tet.nfft, 2 ^ nextpow2(winLen));
analysisWin = hann(winLen, 'periodic');

out = zeros(size(fast));
weight = zeros(size(fast));
freq = (0:nfft-1)' * fs / nfft;
freq = min(freq, fs - freq);
freqWeight = (freq .^ opts.tet.kappa) ./ (freq .^ opts.tet.kappa + opts.tet.cutoffHz ^ opts.tet.kappa + opts.eps);
scoreTrace = zeros(ceil(numel(fast) / hop), 1);
entropyTrace = scoreTrace;
kurtTrace = scoreTrace;
frameId = 0;

for startIdx = 1:hop:(numel(fast) - winLen + 1)
    frameId = frameId + 1;
    idx = startIdx:(startIdx + winLen - 1);
    frame = fast(idx) .* analysisWin;
    spectrum = fft(frame, nfft);
    powerSpec = abs(spectrum(1:floor(nfft/2)+1)).^2;
    prob = powerSpec ./ (sum(powerSpec) + opts.eps);
    entropy = -log(sum(prob .^ opts.tet.q) + opts.eps) / log(numel(prob));
    kurtVal = local_kurtosis(frame);
    kurtNorm = max(0, min(1, (kurtVal - 3) / 10));
    score = max(0, min(1, kurtNorm * (1 - entropy)));
    entropyTrace(frameId) = entropy;
    kurtTrace(frameId) = kurtVal;
    scoreTrace(frameId) = score;
    transientWeight = opts.tet.lowFreqResidualWeight + opts.tet.transientGain * score;
    totalWeight = max(freqWeight, transientWeight);
    enhancedSpectrum = spectrum .* totalWeight;
    frameOut = real(ifft(enhancedSpectrum, nfft));
    frameOut = frameOut(1:winLen) .* analysisWin;
    out(idx) = out(idx) + frameOut;
    weight(idx) = weight(idx) + analysisWin .^ 2;
end

function k = local_kurtosis(x)
x = x(isfinite(x));
if isempty(x)
    k = 3;
    return
end
x = x - mean(x);
v = mean(x .^ 2);
if v <= eps
    k = 3;
else
    k = mean(x .^ 4) / (v ^ 2);
end
end

mask = weight > opts.eps;
fastTet = fast;
fastTet(mask) = out(mask) ./ weight(mask);
reconstructed = slow + (1 - opts.tet.outputBlend) * fast + opts.tet.outputBlend * fastTet;

tetInfo = struct();
tetInfo.slow = slow;
tetInfo.fast = fast;
tetInfo.fastTet = fastTet;
tetInfo.renyiEntropy = entropyTrace(1:frameId);
tetInfo.kurtosis = kurtTrace(1:frameId);
tetInfo.transientScore = scoreTrace(1:frameId);
tetInfo.slowWindowSamples = slowWin;
tetInfo.windowSamples = winLen;
tetInfo.nfft = nfft;
end

function rIdx = normalize_rpeaks_local(rPeaks)
if isempty(rPeaks)
    rIdx = [];
elseif islogical(rPeaks) || all(ismember(unique(rPeaks(:)), [0; 1]))
    rIdx = find(rPeaks(:));
else
    rIdx = round(rPeaks(:));
end
rIdx = unique(rIdx(~isnan(rIdx)));
end
