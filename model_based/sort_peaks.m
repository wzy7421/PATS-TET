function sortedInd = sort_peaks(signal)
%SORT_PEAKS Sorts peaks of absolute signal in descending order


[peaks,peakInd] = findpeaks(abs(signal));
peakmatrix = [peaks(:), peakInd(:)];
sortedpeakmatrix = flipud(sortrows(peakmatrix));
sortedInd = sortedpeakmatrix(:, 2);

end

