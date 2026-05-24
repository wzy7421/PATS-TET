function opts = default_pats_tet_options(fs, varargin)
%DEFAULT_PATS_TET_OPTIONS Dataset-aware defaults for the PATS-TET pipeline.
%
% opts = DEFAULT_PATS_TET_OPTIONS(fs) returns preprocessing, PATS, TET and
% evaluation parameters that match the revised manuscript. The key point is
% that the EMG passband is constrained by the sampling rate:
%   - 200 Hz public recordings: 20-90 Hz
%   - 1024 Hz self-collected recordings: 20-450 Hz

if nargin < 1 || isempty(fs)
    fs = 1024;
end

opts = struct();
opts.fs = fs;
opts.useFiltFilt = true;
opts.filterOrder = 4;
opts.notchHz = 50;
opts.notchWidthHz = 1;

nyquist = fs / 2;
if fs <= 250
    upper = min(90, 0.90 * nyquist);
    opts.windowSamples = round(2.0 * fs);
else
    upper = min(450, 0.90 * nyquist);
    opts.windowSamples = round(2000 * fs / 1024);
end
opts.bandpassHz = [20 upper];
opts.windowOverlap = 0.50;

opts.pats.lambda = 0.15;
opts.pats.templateHalfSeconds = 0.45;
opts.pats.maxTemplateSeconds = 1.20;
opts.pats.minBeats = 4;
opts.pats.residualCorrection = true;
opts.pats.residualMadFactor = 4.0;

opts.tet.q = 2;
opts.tet.windowSamples = max(64, min(256, 2 ^ nextpow2(round(0.25 * fs))));
opts.tet.overlap = 0.50;
opts.tet.nfft = max(512, 2 ^ nextpow2(opts.tet.windowSamples));
opts.tet.kappa = 2;
opts.tet.cutoffHz = opts.bandpassHz(1);
opts.tet.lowFreqResidualWeight = 0.25;
opts.tet.transientGain = 0.75;
opts.tet.outputBlend = 0.65;

opts.eps = 1e-12;

if mod(numel(varargin), 2) ~= 0
    error('Optional overrides must be supplied as name-value pairs.');
end

for ii = 1:2:numel(varargin)
    opts = set_nested_field(opts, varargin{ii}, varargin{ii + 1});
end
end

function s = set_nested_field(s, name, value)
parts = strsplit(name, '.');
if numel(parts) == 1
    s.(parts{1}) = value;
else
    head = parts{1};
    tail = strjoin(parts(2:end), '.');
    if ~isfield(s, head) || ~isstruct(s.(head))
        s.(head) = struct();
    end
    s.(head) = set_nested_field(s.(head), tail, value);
end
end
