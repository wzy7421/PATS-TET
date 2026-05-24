function [ OptParams, Model,num ] = ecg_beat_fitter_2( MeanECG, MeanPhase, num )
%ECG_BEAT_FITTER_2 Parameter estimation of synthetic ECG Model 

meanMeanECG = movmean(MeanECG, 10, 'omitnan');
[peaks,peakIndex] = findpeaks(abs(meanMeanECG));
peakmatrix = [peaks(:) peakIndex(:)];
sortedpeakmatrix = flipud(sortrows(peakmatrix));
sortedIndex = sortedpeakmatrix(:, 2);
num = min(length(sortedIndex), num);
I = sortedIndex(1:num);

tetai = MeanPhase(I);
alphai = 1.2 * MeanECG(I);
bi = .04 * ones(size(alphai));

options = optimset('TolX', 1e-4, 'TolFun', 1e-4, 'MaxIter', 100);
InitParams = [alphai bi tetai];
OptParams = nlinfit(MeanPhase, MeanECG, @ecg_model, InitParams, options);
Model = ecg_model_error(OptParams, MeanECG, MeanPhase, 1);

end

