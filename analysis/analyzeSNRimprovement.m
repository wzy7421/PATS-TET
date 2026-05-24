function [SNRimprovement, SNRinput] = analyzeSNRimprovement(dataWithRPeaks, ...
    data, varargin)
%ANALYZESNRIMPROVMENT
%   INPUT:  dataWithRPeaks  ->  nx5 cell-matrix, where n is the no. of
%                               signals. The first two columns contain 2
%                               channels of measured EMG-signals and detected r peaks. Column 3
%                               contains the measured airway pressure, 4 the time
%                               and 5 the subject number.
%           data            ->  Cell-matrix with same structure as
%                               'dataWithRPeaks' whose SNR improvement
%                               shall be calculated.
%   example:    analyzeSNRimprovement(dataWithRPeaks, channels_to_use, ...
%                   dataKalmanFilter1, ...
%                   dataKalmanFilter2)
%


    % Number of cleaned data sets to analyze
    n = nargin-1;
    
    % skip first and last 10 seconds of analysis because these often contain artifacts
    skip_seconds = 10;    

    disp('Input...')
    SNRinput = calcEMGtoECGratio(dataWithRPeaks, 0, [], skip_seconds);
    disp('First algo...')
    SNRoutput = calcEMGtoECGratio(dataWithRPeaks, 0, data, skip_seconds);

    % Transform to dB
    SNRinput = 20 * log10(SNRinput);
    SNRoutput = 20 * log10(SNRoutput);
    
    % Throw away corrupted or otherwise unusable data sets
    SNRinput = SNRinput(:);
    SNRoutput = SNRoutput(:);

    % calculate actual SNR improvement
    SNRimprovement = zeros(length(SNRinput), n);
    SNRimprovement(:, 1) = SNRoutput - SNRinput;
    
    for ii = 2:n
        disp('Next algo...' )
        SNRoutput = calcEMGtoECGratio(dataWithRPeaks, 0, varargin{ii - 1}, skip_seconds);
        SNRoutput = 20 * log10(SNRoutput);
        SNRoutput = SNRoutput(:);
        improvement = SNRoutput - SNRinput;
        SNRimprovement(:, ii) = improvement;
    end
end
