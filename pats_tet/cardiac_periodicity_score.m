function pm = cardiac_periodicity_score(signalIn, rPeaks, varargin)
%CARDIAC_PERIODICITY_SCORE Unitless cardiac-cycle periodicity score.
%
% PM approaches 1 when cycle-normalized waveforms are highly similar across
% cardiac cycles and approaches 0 when cardiac-cycle components are weak.

p = inputParser;
addParameter(p, 'SamplesPerCycle', 200);
addParameter(p, 'MinCycles', 4);
parse(p, varargin{:});

signalIn = signalIn(:);
if islogical(rPeaks) || all(ismember(unique(rPeaks(:)), [0; 1]))
    rIdx = find(rPeaks(:));
else
    rIdx = round(rPeaks(:));
end
rIdx = unique(rIdx(rIdx > 1 & rIdx < numel(signalIn)));

if numel(rIdx) < p.Results.MinCycles + 1
    pm = NaN;
    return
end

nCycle = min(numel(rIdx) - 1, 200);
cycleMat = zeros(nCycle, p.Results.SamplesPerCycle);
xq = linspace(0, 1, p.Results.SamplesPerCycle);
for ii = 1:nCycle
    idx = rIdx(ii):rIdx(ii + 1) - 1;
    if numel(idx) < 3
        cycleMat(ii, :) = NaN;
        continue
    end
    xp = linspace(0, 1, numel(idx));
    cycleMat(ii, :) = interp1(xp, signalIn(idx), xq, 'linear', 'extrap');
end
cycleMat = cycleMat(all(isfinite(cycleMat), 2), :);
if size(cycleMat, 1) < p.Results.MinCycles
    pm = NaN;
    return
end

cycleMat = cycleMat - mean(cycleMat, 2);
c = corrcoef(cycleMat');
mask = triu(true(size(c)), 1);
vals = abs(c(mask));
pm = mean(vals(isfinite(vals)));
pm = max(0, min(1, pm));
end
