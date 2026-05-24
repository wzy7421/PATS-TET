function metrics = evaluate_reconstruction_metrics(rawSignal, cleanSignal, rPeaks, varargin)
%EVALUATE_RECONSTRUCTION_METRICS Compute DeltaSNR and DeltaPM.
%
% If a clean reference is supplied, DeltaSNR is computed against that
% reference. Otherwise only cardiac-periodicity reduction is reported and
% DeltaSNR is returned as NaN.

p = inputParser;
addParameter(p, 'Reference', []);
addParameter(p, 'Epsilon', 1e-12);
parse(p, varargin{:});

rawSignal = rawSignal(:);
cleanSignal = cleanSignal(:);
metrics = struct();

pmRaw = cardiac_periodicity_score(rawSignal, rPeaks);
pmClean = cardiac_periodicity_score(cleanSignal, rPeaks);
metrics.PMraw = pmRaw;
metrics.PMprocessed = pmClean;
metrics.DeltaPMdB = 20 * log10((pmRaw + p.Results.Epsilon) / (pmClean + p.Results.Epsilon));

ref = p.Results.Reference;
if isempty(ref)
    metrics.SNRrawdB = NaN;
    metrics.SNRprocesseddB = NaN;
    metrics.DeltaSNRdB = NaN;
else
    ref = ref(:);
    n = min([numel(ref), numel(rawSignal), numel(cleanSignal)]);
    ref = ref(1:n);
    rawSignal = rawSignal(1:n);
    cleanSignal = cleanSignal(1:n);
    rawNoise = rawSignal - ref;
    cleanNoise = cleanSignal - ref;
    metrics.SNRrawdB = 10 * log10((mean(ref .^ 2) + p.Results.Epsilon) / (mean(rawNoise .^ 2) + p.Results.Epsilon));
    metrics.SNRprocesseddB = 10 * log10((mean(ref .^ 2) + p.Results.Epsilon) / (mean(cleanNoise .^ 2) + p.Results.Epsilon));
    metrics.DeltaSNRdB = metrics.SNRprocesseddB - metrics.SNRrawdB;
end
end
