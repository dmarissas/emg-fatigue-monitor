function mdf = median_freq(f, P, method)
%MEDIAN_FREQ  Median frequency (MDF) of a power spectrum by numerical integration.
%   mdf = median_freq(f, P) returns the frequency that splits the area under
%   the power spectrum into two equal halves:
%
%       integral_0^MDF P(f) df  =  integral_MDF^fmax P(f) df  =  total / 2
%
%   The running (cumulative) area is built with the trapezoidal rule, and
%   the exact 50 % crossing is found by linear interpolation between bins.
%   mdf = median_freq(f, P, 'simpson') builds the running area with the
%   composite Simpson's rule (exact Simpson value at every second bin,
%   trapezoid for the odd bins in between and for a final odd interval).
%
%   Inputs : f      - frequency vector in Hz, equally spaced, increasing
%            P      - POWER spectrum (|X(f)|^2 or PSD), same length as f
%            method - 'trapz' (default) or 'simpson'
%   Output : mdf    - median frequency in Hz
%
%   See also MEAN_FREQ.

    if nargin < 3 || isempty(method)
        method = 'trapz';
    end
    if ~isvector(f) || ~isvector(P) || numel(f) ~= numel(P) || numel(f) < 3
        error('median_freq:size', ...
              'f and P must be vectors of the same length (>= 3).');
    end
    f = f(:);  P = P(:);
    if any(P < 0)
        error('median_freq:negative', 'P must be a power spectrum (P >= 0).');
    end
    h = f(2) - f(1);
    if any(diff(f) <= 0) || max(abs(diff(f) - h)) > 1e-6 * h
        error('median_freq:spacing', 'f must be increasing and equally spaced.');
    end

    n = numel(P);
    C = zeros(n, 1);                 % C(k) = area from f(1) to f(k)
    switch lower(method)
        case {'trapz', 'trapezoid', 'trapezoidal'}
            for k = 2:n
                C(k) = C(k-1) + h/2 * (P(k-1) + P(k));
            end
        case {'simpson', 'simp'}
            % Even bins (odd MATLAB index 3,5,7,...): exact Simpson panel
            % over the two intervals.  Bins in between: trapezoid step from
            % the last Simpson point.
            for k = 3:2:n
                C(k) = C(k-2) + h/3 * (P(k-2) + 4*P(k-1) + P(k));
            end
            for k = 2:2:n
                C(k) = C(k-1) + h/2 * (P(k-1) + P(k));
            end
        otherwise
            error('median_freq:badMethod', ...
                  'METHOD must be ''trapz'' or ''simpson''.');
    end

    total = C(end);
    if total <= 0
        error('median_freq:zeroPower', 'Total power is zero.');
    end
    half = total / 2;

    % First bin where the running area reaches half of the total
    k = find(C >= half, 1, 'first');
    if k == 1
        mdf = f(1);
        return
    end
    % Linear interpolation between bin k-1 and bin k
    mdf = f(k-1) + (half - C(k-1)) / (C(k) - C(k-1)) * h;
end
