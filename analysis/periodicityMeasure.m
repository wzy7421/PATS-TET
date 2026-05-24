function pm = periodicityMeasure(signal, rWaveIndex, phase)
%PERIODICITYMEASURE Calculates the ECG-related periodicity measure
%proposed by Sameni, Shamsollahi and Jutten (2008).
%   Calculates Pearson's correlation coefficient between a signal
%   and a version of the signal that is shifted adaptively, such that
%   each sample is compared to the sample in the following ECG beat
%   that occurs at the same relative phase of the ECG cycle.
%
%   Returns a number between 0 (no correlation) and 1 (exact
%   correlation) that indicates the relative strength of the ECG 
%   component in the signal.
%
%   Has been proposed in Sameni, Shamsollahi, Jutten (2008): "Model-
%   based Bayesian filtering of cardiac contaminants from biomedical
%   recordings."

m = length(rWaveIndex);

kplustau = zeros(size(signal));

start = 40;
currentPhase = phase(rWaveIndex(start):rWaveIndex(start+1)-1);

for i = start+1:m-1 % go through phase sections
    nextPhase = phase(rWaveIndex(i):rWaveIndex(i+1)-1);
    currentTau = findTau(currentPhase, nextPhase);
    kplustau(rWaveIndex(i-1):rWaveIndex(i)-1) = rWaveIndex(i) + currentTau;
    currentPhase = nextPhase;
end

kplustau = kplustau(rWaveIndex(start):rWaveIndex(m-1)-1);
k = rWaveIndex(start):rWaveIndex(m-1)-1;

corrcoeffs = abs(corrcoef(signal(k), signal(kplustau)));
pm = corrcoeffs(1,2);

end


function tau = findTau(currentPhase, nextPhase)
%FINDTAU Used by function periodicityMeasure().
%   INPUT:  currentPhase    ->  Vector that contains one phase section
%                               between two r peaks (values between -pi and
%                               pi).
%           nextPhase       ->  Vector with following phase section. Both
%                               vectors don't need to have same length.
%   OUTPUT: tau             ->  Vector with same length as 'currentPhase'.
%                               tau defines the index of dual sample in 'nextphase'
%                               for every sample of 'currentphase'.

tau = zeros(size(currentPhase));

for i = 1:length(currentPhase)
    [~, tau(i)] = min(abs(nextPhase - currentPhase(i)));
end

end
