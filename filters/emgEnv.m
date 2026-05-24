function sigOut = emgEnv(sigIn, length, type)
%EMGENV Calculates Envelope of EMG signal by specified method.
%   INPUT:  sigIn   ->  Vector with EMG signal.
%           length  ->  windowlength for e.g. Moving Mean
%           type    ->  Possible methods are: 
%                       'rms', root-mean-squares
%                       'med', Median
%                       'abs', Moving Mean of absolute signal
%


    if type == 'rms'
        sigOut = sqrt(movmean(sigIn.^2, length));
    elseif type == 'med'
        sigOut = sqrt(movmedian(sigIn.^2, length));
    elseif type == 'abs'
        sigOut = movmean(abs(sigIn), length);
    elseif type == 'cwt'
        sigOut = cwtEmgEnvelope(sigIn, length);
    end
end