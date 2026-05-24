function [cleanSignal, artifactEstimate, debug] = pats_template_subtraction_revised(signalIn, rPeaks, fs, opts)
%PATS_TEMPLATE_SUBTRACTION_REVISED Robust adaptive ECG template subtraction.
%
% This lightweight implementation follows the revised manuscript notation:
% Ti(t) = alpha_i * f(mu_i, sigma_i^2, theta_i; t), where
% f = T0(t) * [1 + lambda * tanh(z_i(t) / theta_i)].
%
% It is intended as a transparent, reproducible PATS implementation for
% manuscript experiments and examples. The original heavy PATS.m is retained
% for the model-based baseline.

if nargin < 4 || isempty(opts)
    opts = default_pats_tet_options(fs);
end

signalIn = signalIn(:);
rIdx = normalize_rpeaks(rPeaks);
rIdx = rIdx(rIdx > 1 & rIdx < numel(signalIn));
if numel(rIdx) < opts.pats.minBeats
    cleanSignal = signalIn;
    artifactEstimate = zeros(size(signalIn));
    debug = struct('reason', 'Not enough R-peaks for template subtraction.');
    return
end

rr = diff(rIdx);
halfLen = min(round(opts.pats.templateHalfSeconds * fs), floor(0.45 * median(rr)));
halfLen = min(halfLen, round(opts.pats.maxTemplateSeconds * fs / 2));
halfLen = max(8, halfLen);
win = (-halfLen:halfLen)';

valid = rIdx + win(1) >= 1 & rIdx + win(end) <= numel(signalIn);
rIdxValid = rIdx(valid);
beats = zeros(numel(rIdxValid), numel(win));
for ii = 1:numel(rIdxValid)
    beats(ii, :) = signalIn(rIdxValid(ii) + win)';
end

template0 = median(beats, 1)';
template0 = template0 - median(template0);
den = sum(template0 .^ 2) + opts.eps;

artifactSum = zeros(size(signalIn));
weightSum = zeros(size(signalIn));
taper = hann(numel(win));
alpha = zeros(numel(rIdxValid), 1);
theta = zeros(numel(rIdxValid), 1);

for ii = 1:numel(rIdxValid)
    idx = rIdxValid(ii) + win;
    beat = signalIn(idx);
    mu = mean(beat(isfinite(beat)));
    sigma = std(beat(isfinite(beat))) + opts.eps;
    alpha(ii) = sum((beat - mu) .* template0) / den;
    residual = beat - alpha(ii) * template0;
    theta(ii) = 1.4826 * local_mad(residual) + opts.eps;
    z = (beat - mu) ./ sigma;
    thetaZ = 1.4826 * local_mad(z) + opts.eps;
    f = template0 .* (1 + opts.pats.lambda * tanh(z ./ thetaZ));
    adaptiveTemplate = alpha(ii) * f;
    artifactSum(idx) = artifactSum(idx) + adaptiveTemplate .* taper;
    weightSum(idx) = weightSum(idx) + taper;
end

artifactEstimate = zeros(size(signalIn));
mask = weightSum > opts.eps;
artifactEstimate(mask) = artifactSum(mask) ./ weightSum(mask);
cleanSignal = signalIn - artifactEstimate;

if opts.pats.residualCorrection
    cleanSignal = correct_residual_spikes(cleanSignal, rIdxValid, halfLen, theta, opts);
end

debug = struct();
debug.rPeaks = rIdxValid;
debug.template0 = template0;
debug.alpha = alpha;
debug.theta = theta;
debug.templateWindow = win;
debug.halfLen = halfLen;
end

function rIdx = normalize_rpeaks(rPeaks)
if islogical(rPeaks) || all(ismember(unique(rPeaks(:)), [0; 1]))
    rIdx = find(rPeaks(:));
else
    rIdx = round(rPeaks(:));
end
rIdx = unique(rIdx(~isnan(rIdx)));
end

function y = correct_residual_spikes(y, rIdx, halfLen, theta, opts)
for ii = 1:numel(rIdx)
    idx = max(1, rIdx(ii) - halfLen):min(numel(y), rIdx(ii) + halfLen);
    local = y(idx);
    thr = opts.pats.residualMadFactor * max(theta(ii), 1.4826 * local_mad(local) + opts.eps);
    bad = abs(local - median(local(isfinite(local)))) > thr;
    if any(bad) && any(~bad)
        x = (1:numel(local))';
        local(bad) = interp1(x(~bad), local(~bad), x(bad), 'linear', 'extrap');
        y(idx) = local;
    end
end

function v = local_mad(x)
x = x(isfinite(x));
if isempty(x)
    v = 0;
else
    med = median(x);
    v = median(abs(x - med));
end
end
end
