%DEMO_PATS_TET_SYNTHETIC Minimal reproducible PATS-TET example.
%
% This demo does not require the private measurement dataset. It creates a
% clean EMG-like signal, adds ECG-like cardiac artifacts, runs PATS-TET, and
% reports DeltaSNR and DeltaPM.

close all;

if exist('pats_tet_filter_signal', 'file') ~= 2
    rootDir = fileparts(fileparts(mfilename('fullpath')));
    addpath(fullfile(rootDir, 'analysis'));
    addpath(fullfile(rootDir, 'filters'));
    addpath(fullfile(rootDir, 'pats_tet'));
end

fs = 1024;
durationSeconds = 20;
t = (0:1/fs:durationSeconds-1/fs)';
rPeaks = false(size(t));
rr = round(0.82 * fs);
rIdx = round(0.8 * fs):rr:numel(t)-round(0.8 * fs);
rPeaks(rIdx) = true;

rng(7);
cleanEmg = 0.08 * randn(size(t));
burstCenters = [3.2 6.5 9.8 13.5 16.2];
for ii = 1:numel(burstCenters)
    env = exp(-0.5 * ((t - burstCenters(ii)) / 0.22) .^ 2);
    carrier = sin(2*pi*85*t + 0.3*randn) + 0.5*sin(2*pi*135*t);
    cleanEmg = cleanEmg + 0.35 * env .* carrier;
end

ecgArtifact = zeros(size(t));
qrsWidth = round(0.035 * fs);
qrsX = (-qrsWidth:qrsWidth)' / fs;
qrsTemplate = 1.2 * exp(-0.5 * (qrsX / 0.012) .^ 2) - 0.35 * exp(-0.5 * ((qrsX - 0.025) / 0.020) .^ 2);
for ii = 1:numel(rIdx)
    idx = rIdx(ii)-qrsWidth:rIdx(ii)+qrsWidth;
    if idx(1) > 0 && idx(end) <= numel(t)
        scale = 0.7 + 0.25 * sin(2*pi*ii/9);
        ecgArtifact(idx) = ecgArtifact(idx) + scale * qrsTemplate;
    end
end
rawEmg = cleanEmg + ecgArtifact + 0.02 * sin(2*pi*50*t);

[patsTet, details] = pats_tet_filter_signal(rawEmg, rPeaks, fs);
metrics = evaluate_reconstruction_metrics(rawEmg, patsTet, rPeaks, 'Reference', cleanEmg);

fprintf('PATS-TET demo metrics\n');
fprintf('DeltaSNR: %.2f dB\n', metrics.DeltaSNRdB);
fprintf('DeltaPM:  %.2f dB\n', metrics.DeltaPMdB);
fprintf('Preprocessing band: %.1f-%.1f Hz\n', details.preprocessing.bandpassHz(1), details.preprocessing.bandpassHz(2));

figure('Name', 'PATS-TET synthetic demo');
subplot(4,1,1); plot(t, cleanEmg); title('Reference clean EMG'); grid on;
subplot(4,1,2); plot(t, rawEmg); title('ECG-contaminated EMG'); grid on;
subplot(4,1,3); plot(t, details.artifactEstimate); title('Estimated ECG artifact by PATS'); grid on;
subplot(4,1,4); plot(t, patsTet); title('PATS-TET reconstructed EMG'); xlabel('Time [s]'); grid on;
