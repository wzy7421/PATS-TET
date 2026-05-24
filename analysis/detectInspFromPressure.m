function activity = detectInspFromPressure(pressure, fs)
%DETECTINSPFROMPRESSURE Detect inspirations in pressure signal
%
%   Inspiration (negative pressure) defines EMG activity. A safety phase of
%   0.05 seconds is added. Output of this function is a mask array.
%

    safetyPhase = ceil(0.05 * fs);

    thresh = -0.45;
    zeropm = find(diff(sign(pressure - thresh)) < 0);
    zeromp = find(diff(sign(pressure - thresh)) > 0);
    if zeromp(1) < zeropm(1)
        zeromp = zeromp(2:end);
    end
    if zeropm(end) > zeromp(end)
        zeropm = zeropm(1:end-1);
    end

    M = length(zeropm);
    activity = zeros(size(pressure));
    for i = 1:M
        activity(zeropm(i):zeromp(i) + safetyPhase) = 1;
    end

end