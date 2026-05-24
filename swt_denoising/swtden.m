function [out, wDEC, thresholds, gates] = swtden(x, peaks, varargin)
% SWTDEN Shrinkage Denoising using a-trous wavelet decomposition (swt) 

if nargin > 2
	sorh = varargin{1};
else
	sorh = 'h';
end

if nargin > 3
	n = varargin{2};
else
	n = 4;
end

if nargin > 4
	w = varargin{3};
else
	w = 'db4';
end

if nargin > 5
	fixed_thresh = varargin{4};
else
	fixed_thresh = 4.5;
end

% Calculate gates
gates = get_gates(peaks, 102);

% Signal Extension by zero padding
pow = 2^n;
l = length(x);
len_extended = ceil(l/pow)*pow;
zpd = zeros(len_extended-l,1);
x_zpd = [x;zpd];
gates = [gates(:);zpd];

% Wavelet decomposition of x.
wDEC = swt(x_zpd,n,w);

% Gate out R-peaks in wavelet subbands
wDEC_gated = wDEC;
wDEC_gated(:,gates==1) = NaN;

% Custom threshold coefficients
win_len = 1000;
s = noise_est(wDEC_gated(1:end-1,:), win_len);

thresholds = zeros(size(wDEC));
wxd = wDEC;

for k = 1:(n)
    threshold = fixed_thresh * s(k, :);
    thresholds(k, :) = threshold;
    wxd(k, :) = wthresh(wDEC(k,:), sorh, threshold);
end

% Wavelet reconstruction
xd = iswt(wxd,w);

% Return results
wDEC = wDEC(:, 1:l);
xd = xd(1:l);
thresholds = thresholds(:, 1:l);
gates = gates(1:l);

out = x - xd';

end


function stdc = noise_est(signal, win_len)
% Estimate noise level

nblev = size(signal, 1);
stdc = zeros(size(signal));

for k = 1:nblev
    stdc(k, :) = medfilt1(abs(signal(k, :)), win_len, 'omitnan') / 0.6745;
    stdc(k, 1:ceil(win_len/2)) = stdc(k, ceil(win_len / 2));
    stdc(k, end - ceil(win_len/2):end) = stdc(k, end - ceil(win_len/2));
end

end


function gates = get_gates( rpeaks, samples )

samples = floor(samples/2) * 2;

rpeak_indx = find(rpeaks==1);

gates = zeros(size(rpeaks));
for i=1:length(rpeak_indx)
    gates(max(rpeak_indx(i) - samples/2, 1):min(rpeak_indx(i) + samples/2, length(rpeaks))) = 1;
end

end

