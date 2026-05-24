function plot_pm_snr_improvement(dataWithRPeaks, filename, varargin)
%PLOT_PM_SNR_IMPROVEMENT Calculates and plots the improvement of
%periodicity measurement and signal-to-noise ratio of the ECG-removed
%signals compared to raw EMG signals.


algo_data = varargin(1:2:end);
algo_names = varargin(2:2:end);

[SNRimprovement, ~] = analyzeSNRimprovement(dataWithRPeaks, algo_data{:});
[pmImprovement, ~] = analyzePeriodicityMeasurement(dataWithRPeaks, [], algo_data{:});

fig = figure;
sp_snr = subplot(2,1,1);
title(sp_snr, 'SNR improvement')
ylabel(sp_snr, '\Delta SNR [dB]')
box on
grid on
hold on
sp_pm = subplot(2,1,2);
title(sp_pm, 'Periodicity Measure improvement')
ylabel(sp_pm, '\Delta PM [dB]')
box on
grid on
hold on

boxplot(sp_snr, SNRimprovement, 'Labels', algo_names)
boxplot(sp_pm, pmImprovement, 'Labels', algo_names)

print_fig_to_png(fig, filename, 14, 10);
end

