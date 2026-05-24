close all
clear
%% 
rootDir = fileparts(mfilename('fullpath'));
if isempty(rootDir)
    rootDir = pwd;
end

addpath(fullfile(rootDir, 'analysis'))
addpath(fullfile(rootDir, 'ecg_utils'))
addpath(fullfile(rootDir, 'emd'))
addpath(fullfile(rootDir, 'filters'))
addpath(fullfile(rootDir, 'format_specific_utils'))
addpath(fullfile(rootDir, 'model_based'))
addpath(fullfile(rootDir, 'pats'))
addpath(fullfile(rootDir, 'pats_tet'))
addpath(fullfile(rootDir, 'swt_denoising'))
addpath(fullfile(rootDir, 'template_subtraction'))

fprintf('Load data... \n')
dataDir = fullfile(rootDir, '..', 'data');
csvDir = fullfile(dataDir, 'csv');
resultsDir = fullfile(rootDir, '..', 'results');
subject1Csv = fullfile(csvDir, 'subject1.csv');
subject2Csv = fullfile(csvDir, 'subject2.csv');
subject1Zip = fullfile(dataDir, 'subject1.zip');
subject2Zip = fullfile(dataDir, 'subject2.zip');

if exist(subject1Csv, 'file') ~= 2 || exist(subject2Csv, 'file') ~= 2
    if exist(subject1Zip, 'file') == 2 && exist(subject2Zip, 'file') == 2
        if ~exist(csvDir, 'dir')
            mkdir(csvDir);
        end
        unzip(subject1Zip, csvDir)
        unzip(subject2Zip, csvDir)
    else
        fprintf(['\nNo private measurement data were found under ../data.\n' ...
            'Expected either ../data/csv/subject1.csv and subject2.csv,\n' ...
            'or ../data/subject1.zip and subject2.zip.\n\n' ...
            'Running the reproducible synthetic PATS-TET demo instead.\n' ...
            'Place your private data in ../data/ to run the full baseline comparison.\n\n']);
        run(fullfile(rootDir, 'examples', 'demo_pats_tet_synthetic.m'));
        return
    end
end
rawData = load_measured_signals(csvDir);

fs = 1024;
windowEMG = fs/4;
f0 = 50;
use_filtfilt = true;
patsTetOpts = default_pats_tet_options(fs);

if ~exist(resultsDir, 'dir')
    mkdir(resultsDir);
end

%% Preprocessing and R-Peak Detection 预处理和R峰检测
fprintf('\n Preprocessing... \n')
% Power line removal
algoPL = @(sig) butter_filt_stabilized(sig, [f0-1 f0+1], fs, 'stop', use_filtfilt, 2);
tempData = filter_signals(rawData, algoPL, [1 2]);
% Low-pass against aliasing
algoLP = @(sig) butter_filt_stabilized(sig, 511.9999, fs, 'low', use_filtfilt, 6);
tempData = filter_signals(tempData, algoLP, [1 2]);
% Smooth pressure signal
algoAF = @(sig) movmean(sig, 5, 'omitnan');
tempData = filter_signals(tempData, algoAF, 3);
fprintf('\n R-Peak Detection... \n')
algoRPeak = @(sig, time) [sig, peak_detection(butter_filt_stabilized(sig, 10, fs, 'high', use_filtfilt, 6), fs, time)'];
dataWithRPeaks = filter_signals(tempData, algoRPeak, [1 2], 0, 1);

fprintf('\n Baseline Removal... \n')
% 2nd order 10 Hz high-pass for BL removal + some ECG removal
hp10 =  @(sig, rpeaks) [butter_filt_stabilized(sig, 10, fs, 'high', use_filtfilt, 2), rpeaks];
dataWithRPeaksHP10 = filter_signals(dataWithRPeaks, hp10, [1 2], 1);

% 6th order 20 Hz high-pass for BL removal + some ECG removal
hp20 =  @(sig, rpeaks) [butter_filt_stabilized(sig, 20, fs, 'high', use_filtfilt, 6), rpeaks];
dataWithRPeaksHP20 = filter_signals(dataWithRPeaks, hp20, [1 2], 1);

%% ECG-Artifact Removal ECG伪影消除
% Template Subtraction (TS)
fprintf('\n Template Subtraction (TS)... \n')
name = fullfile(resultsDir, 'dataTS.mat');
if isempty(dir(name))
    dataTS = filter_signals(dataWithRPeaksHP20, ...
        @template_subtraction, [1 2], 1);
    save(name, 'dataTS');
else
    load(name)
end

% Adaptive Template Subtraction (ATS)
fprintf('\n Adaptive Template Subtraction (ATS)... \n')
name = fullfile(resultsDir, 'dataATS.mat');
if isempty(dir(name))
    dataATS = filter_signals(dataWithRPeaksHP20, ...
        @adaptive_template_subtraction, [1 2], 1);
    save(name, 'dataATS');
else
    load(name)
end
%% 
% High-pass filter with 200 Hz cutoff frequency (HP200)
fprintf('\n 200 Hz high-pass filter (HP200)... \n')
name = fullfile(resultsDir, 'dataHP200.mat');
if isempty(dir(name))
    dataHP200 = ...
		filter_signals(dataWithRPeaks, ...
            @(signal) butter_filt_stabilized(signal, 200, fs, 'high', use_filtfilt, 3), [1 2]);
    save(name, 'dataHP200');
else
    load(name)
end

% Adaptive Template Subtraction and subsequent high-pass filtering (ATS + HP200)
name = fullfile(resultsDir, 'dataATS_HP200Last.mat');
if isempty(dir(name))
    dataATS_HP200Last = filter_signals(dataATS, ...
        @(signal) butter_filt_stabilized(signal, 200, fs, 'high', use_filtfilt, 3), [1 2]);
    save(name, 'dataATS_HP200Last');
else
    load(name)
end


% Stationary Wavelet Transform (SWT)
fprintf('\n Wavelet Transform (SWT)... \n')
name = fullfile(resultsDir, 'dataSWT.mat');
if isempty(dir(name))
    swt = @(signal, rPeaks) ...
		swtden(signal, rPeaks, 'h', 3, 'db2', 4.5);
    dataSWT = filter_signals(dataWithRPeaks, swt, [1 2], 1);
    save(name, 'dataSWT');
else
    load(name)
end
%% 
% Second order Extended Kalman Smoother (EKS2)
fprintf('\n Extended Kalman Smoother (EKS2)... \n')
name = fullfile(resultsDir, 'dataEKS2.mat');
if isempty(dir(name))
    ekf2 = @(signal, rpeaks) kalman_filter_2(signal, rpeaks);
    [~, dataEKS2] = ...
		filter_signals(dataWithRPeaksHP10, ekf2, [1 2], 1);
    save(name, 'dataEKS2');
else
    load(name)
end

% 25th order Extended Kalman Smoother (EKS25)
fprintf('\n Extended Kalman Smoother (EKS25)... \n')
name = fullfile(resultsDir, 'dataEKS25.mat');
if isempty(dir(name))
    ekf25 = @(signal, rpeaks) kalman_filter_25(signal, rpeaks);
    [~, dataEKS25] = ...
		filter_signals(dataWithRPeaksHP10, ekf25, [1 2], 1);
    save(name, 'dataEKS25');
else
    load(name)
end

% Empirical Mode Decomposition (EMD)
fprintf('\n Empirical Mode Decomposition (EMD)... \n')
name = fullfile(resultsDir, 'dataEMD.mat');
if isempty(dir(name))
    emd = @(signal) EMD(signal, 60, 1);
    dataEMD = filter_signals(dataWithRPeaksHP20, emd, [1 2], 0);
    save(name, 'dataEMD');
else
    load(name)
end

% Probabilistic Adaptive Template Subtraction (PATS)
fprintf('\n Probabilistic Adaptive Template Subtraction (PATS)... \n')
name = fullfile(resultsDir, 'dataPATS.mat');
if isempty(dir(name))
    pats = @(signal, rpeaks) PATS(signal, rpeaks, 0);
    [~, dataPATS] = ...
        filter_signals(dataWithRPeaksHP20, pats, [1 2], 1);
    save(name, 'dataPATS');
else
    load(name)
end

% Probabilistic Adaptive Template Subtraction + Transient Extraction Transform (PATS-TET)
fprintf('\n PATS-TET reconstruction... \n')
name = fullfile(resultsDir, 'dataPATS_TET.mat');
if isempty(dir(name))
    patsTet = @(signal, rpeaks) pats_tet_filter_signal(signal, rpeaks, fs, ...
        'bandpassHz', patsTetOpts.bandpassHz, ...
        'tet.q', patsTetOpts.tet.q);
    dataPATS_TET = filter_signals(dataWithRPeaks, patsTet, [1 2], 1);
    save(name, 'dataPATS_TET');
else
    load(name)
end


%% Results
plot_results(dataWithRPeaks, [], fullfile(resultsDir, 'raw_data'))

fprintf('\n Plot results... \n')
plot_results(dataWithRPeaks, [], fullfile(resultsDir, 'denoised_data'), ...
    'TS', dataTS, ...
    'ATS', dataATS, ...
    'HP200', dataHP200, ...
    'ATS+HP200', dataATS_HP200Last, ...
    'EKS2', dataEKS2, ...
    'EKS25', dataEKS25, ...
    'SWT', dataSWT,...
    'EMD', dataEMD, ...
	'PATS', dataPATS, ...
    'PATS-TET', dataPATS_TET);


%% Analysis
fprintf('\n Evaluate results...\n')
plot_pm_snr_improvement(dataWithRPeaksHP20, fullfile(resultsDir, 'pm_snr'), ...
    dataTS, 'TS', ...
    dataATS, 'ATS', ...
    dataHP200, 'HP200', ...
    dataATS_HP200Last, 'ATS+HP200', ...
    dataEKS2, 'EKS2', ...
    dataEKS25, 'EKS25', ...
    dataSWT, 'SWT', ...
    dataEMD, 'EMD', ...
	dataPATS, 'PATS', ...
    dataPATS_TET, 'PATS-TET');

plot_frequency_spectrum(fs, fullfile(resultsDir, 'spectrum'), ...
    dataWithRPeaks, 'raw', ...
    dataTS, 'TS', ...
    dataATS, 'ATS', ...
    dataHP200, 'HP200', ...
    dataATS_HP200Last, 'ATS+HP200', ...
    dataEKS2, 'EKS2', ...
    dataEKS25, 'EKS25', ...
    dataSWT, 'SWT', ...
    dataEMD, 'EMD', ...
	dataPATS, 'PATS', ...
    dataPATS_TET, 'PATS-TET');
