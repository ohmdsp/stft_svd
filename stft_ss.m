function [psd, info] = stft_ss(num_freqs, window, T, p, factor, sigs, x)
% STFT_SS  Spectrum of one analysis window after subspace linear prediction
%          extrapolation of the data.
%
%   [psd, info] = stft_ss(num_freqs, window, T, p, factor, sigs, x)
%
% The N samples in x are extended forward and backward with linear prediction,
% and the longer sequence is windowed and transformed. The prediction
% coefficients come from the covariance method, solved with a truncated SVD
% that keeps only the largest singular values (the signal subspace).
%
%   num_freqs  number of frequency bins, a power of 2 and >= factor*N
%   window     0 none, 1 Hamming, 2 Nuttall (applied after extrapolation)
%   T          sample interval in seconds
%   p          linear prediction order
%   factor     length after extrapolation divided by N (1 = no extrapolation)
%   sigs       largest number of singular values to keep, sigs <= p.
%              A complex tone needs one; a real tone needs two.
%   x          vector of data samples, real or complex
%
%   psd        num_freqs x 1 power spectral density from -1/(2T) to 1/(2T)
%   info       struct with fields
%                rank  singular values kept (0 if the SVD solution was rejected)
%                order order of the fallback covariance solution (0 if not used)
%                y     the extended data
%
% If the prediction filter is unstable the rank is reduced. If no rank works, a
% low order covariance solution without the SVD is tried. If that also fails
% the data is not extended.

max_radius = 1.02;     % largest pole radius accepted

if ~isvector(x), error('x must be a vector.'), end
y = x(:);
N = length(y);
if sigs > p,     error('sigs cannot be larger than p.'), end
if 2*p > N,      error('p is too large for this window length.'), end
if factor < 1,   error('factor must be 1 or more.'), end
ext = round((factor-1)*N/2);          % samples added at each end
if num_freqs < N + 2*ext
    error('num_freqs must be at least factor*length(x).')
end

info.rank = 0;
info.order = 0;
af = [];

if ext > 0 && any(y)
    % Covariance method:  Xf*af = -y(p+1:N)  and  Xb*ab = -y(1:N-p)
    [Uf,Sf,Vf] = svd(toeplitz(y(p:N-1), y(p:-1:1)), 0);
    [Ub,Sb,Vb] = svd(hankel(y(2:N-p+1), y(N-p+1:N)), 0);
    sf = diag(Sf);
    sb = diag(Sb);
    kmax = min([sigs, sum(sf > N*eps*sf(1)), sum(sb > N*eps*sb(1))]);
    for k = kmax:-1:1
        a = -Vf(:,1:k)*((Uf(:,1:k)'*y(p+1:N))./sf(1:k));
        b = -Vb(:,1:k)*((Ub(:,1:k)'*y(1:N-p))./sb(1:k));
        if pole_radius(a) < max_radius && pole_radius(b) < max_radius
            af = a;  ab = b;  info.rank = k;
            break
        end
    end
    if info.rank == 0
        for k = kmax:-1:1
            try
                [rho_f,a,rho_b,b] = covar(k, y);  %#ok<ASGLU>
            catch
                continue                % covar stops on a perfect or singular fit
            end
            if pole_radius(a) < max_radius && pole_radius(b) < max_radius
                af = a;  ab = b;  info.order = k;
                break
            end
        end
    end
end

if ~isempty(af)
    % Pull any pole outside the unit circle back onto it, so that the
    % extrapolated data cannot grow.
    af = limit_poles(af);
    ab = limit_poles(ab);
    q = length(af);
    z = [zeros(ext,1); y; zeros(ext,1)];
    for n = ext+N+1 : 2*ext+N
        z(n) = -af.'*z(n-1:-1:n-q);
    end
    for n = ext:-1:1
        z(n) = -ab.'*z(n+1:n+q);
    end
    y = z;
end
info.y = y;
psd = perogram_marple(num_freqs, window, 0, length(y), T, y);
end

function r = pole_radius(a)
r = max(abs(roots([1; a])));
if isempty(r), r = 0; end
end

function a = limit_poles(a)
r = roots([1; a]);
if any(abs(r) > 1)
    r = r./max(1, abs(r));
    c = poly(r).';
    if isreal(a), c = real(c); end
    n = length(a);
    a = [c(2:end); zeros(n+1-length(c),1)];
end
end
