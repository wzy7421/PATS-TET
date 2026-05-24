function E = ecg_model_error(X,ECGmn,Phasemn,flag)
% ECG_MODEL_ERROR Synthetic ECG model error

L = (length(X)/3);
ECGmn = ECGmn(:);
Phasemn = Phasemn(:);

alphai = X(1:L);
bi = X(L+1:2*L);
tetai = X(2*L+1:3*L);

Z = zeros(size(ECGmn));
for j = 1:length(alphai),
    dtetai = rem(Phasemn - tetai(j) + pi,2*pi)-pi;
    Z = Z + alphai(j) .* exp(-dtetai .^2 ./ (2*bi(j) .^ 2));
end

if(flag==0)
    E = std(abs(Z-ECGmn));
elseif(flag==1)
    E = Z;
end