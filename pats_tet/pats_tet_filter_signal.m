function [cleanSignal, details] = pats_tet_filter_signal(signalIn, rPeaks, fs, varargin)
%PATS_TET_FILTER_SIGNAL End-to-end PATS-TET denoising for one sEMG channel.
%
% [cleanSignal, details] = PATS_TET_FILTER_SIGNAL(signalIn, rPeaks, fs)
% applies sampling-rate-compatible preprocessing, robust PATS ECG artifact
% suppression, and TET transient reconstruction.

if nargin < 3 || isempty(fs)
    fs = 1024;
end

opts = default_pats_tet_options(fs, varargin{:});
[preprocessed, prepInfo] = preprocess_emg_signal(signalIn, fs, opts);
[patsClean, artifact, patsInfo] = pats_template_subtraction_revised(preprocessed, rPeaks, fs, opts);
[cleanSignal, tetInfo] = tet_reconstruct(patsClean, fs, rPeaks, opts);

details = struct();
details.options = opts;
details.preprocessing = prepInfo;
details.patsClean = patsClean;
details.artifactEstimate = artifact;
details.pats = patsInfo;
details.tet = tetInfo;
end
