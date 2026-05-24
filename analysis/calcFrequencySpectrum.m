function [P1, f] = calcFrequencySpectrum(signal, varargin)
%CALCFREQUENCYSPECTRUM 
%
%   INPUT:  signal  ->  Vector with one signal.
%           fs      ->  Sampling frequency in Hz.
%   OUPUT:  P1      ->  Vector with spectral power density estimate of 'signal'
%                       calculated by multi-taper method
%           f       ->  Vector with same length as 'P1' that contains
%                       corresponding frequency scale.
%


if nargin <= 1
    fs = 1024;
else 
    fs = varargin{1};
end

% Use the default Hamming window, 50% overlap, and default choice of NFFT
%[P1, f] = pwelch(signal, window_len, [], nfft, fs);
[P1, f] = pmtm(signal, 15, 4096, fs);

end