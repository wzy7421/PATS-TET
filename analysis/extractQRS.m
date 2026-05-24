function [QRScomplexes, QRS_mask] = extractQRS(signal, rWaveIndex, fs)
%EXTRACTQRS Sectioning of input signal with the help of detected r peaks.
%   QRS-complexes and part of t-Wave are selected from an ECG signal or
%   cardiac contaminated EMG signal.
%   INPUT:  signal      ->  Vector with EMG or ECG signal.
%           rWaveIndex  ->  Vector that contains indices of detected r
%                           peaks in 'signal'.
%           fs          ->  Sampling frequency
%   OUTPUT: QRScomplexes->  Vector that contains only selected QRS
%                           complexes
%           QRS_mask    ->  Vector with same length as 'signal' that is 1 if
%                           sample belongs to QRS complexes, 0 else.
%


numQRS = length(rWaveIndex);
% Mean QRS complex duration is 80 ms
meanQRSlengthLeft = ceil(0.15 * fs);
meanQRSlengthRight = ceil(0.15 * fs);
startQRS = max(rWaveIndex-meanQRSlengthLeft, 1);
endQRS = min(rWaveIndex+meanQRSlengthRight, length(signal));

QRS_mask = zeros(size(signal));
for i = 1:numQRS
    QRS_mask(startQRS(i):endQRS(i)) = 1;
end

QRScomplexes = signal(QRS_mask~=0);

end