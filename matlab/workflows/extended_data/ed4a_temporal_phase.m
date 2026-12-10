function [Y,audit] = ed4a_temporal_phase(X,seed)
% Independent phase offsets per spatial row; FFT ONLY along time (dimension2).
% Preserve DC and even-length Nyquist coefficients and Hermitian symmetry.
assert(isreal(X)&&all(isfinite(X(:))));
rng(seed,'twister');n=size(X,2);F=fft(X,[],2);G=F;
positive=2:floor((n+1)/2);
G(:,positive)=F(:,positive).*exp(2i*pi*rand(size(X,1),numel(positive)));
G(:,n-positive+2)=conj(G(:,positive));
Z=ifft(G,[],2);audit.max_imaginary=max(abs(imag(Z(:))));Y=real(Z);
audit.relative_spectrum_error=max(abs(abs(fft(Y,[],2))-abs(F)),[],2)./max(1,max(abs(F),[],2));
audit.relative_spectrum_error=max(audit.relative_spectrum_error);
audit.max_mean_error=max(abs(mean(Y,2)-mean(X,2)));
audit.max_variance_error=max(abs(var(Y,0,2)-var(X,0,2)));
assert(audit.max_imaginary<1e-10&&audit.relative_spectrum_error<1e-10);
assert(audit.max_mean_error<1e-10&&audit.max_variance_error<1e-10);
end
