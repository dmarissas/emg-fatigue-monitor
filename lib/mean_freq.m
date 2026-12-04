function mnf = mean_freq(f, P, method)
%MEAN_FREQ  Mean frequency (MNF) of a power spectrum by numerical integration.
%   mnf = mean_freq(f, P) returns
%
%             integral( f * P(f) df )
%       MNF = -----------------------
%               integral( P(f) df )
%
%   with both integrals computed by the trapezoidal rule.
%   mnf = mean_freq(f, P, 'simpson') uses the composite Simpson's rule.
%
%   Inputs : f      - frequency vector in Hz, equally spaced, increasing
%            P      - POWER spectrum (|X(f)|^2 or PSD), same length as f
%            method - 'trapz' (default) or 'simpson'
%   Output : mnf    - mean frequency in Hz
%
%   The integrals are written out by hand (no trapz/integral calls) so the
%   two rules can be compared.  See also MEDIAN_FREQ.

    if nargin < 3 || isempty(method)
        method = 'trapz';
    end
    [f, P] = check_spectrum(f, P);

    switch lower(method)
        case {'trapz', 'trapezoid', 'trapezoidal'}
            num = trap_rule(f, f .* P);
            den = trap_rule(f, P);
        case {'simpson', 'simp'}
            num = simpson_rule(f, f .* P);
            den = simpson_rule(f, P);
        otherwise
            error('mean_freq:badMethod', ...
                  'METHOD must be ''trapz'' or ''simpson''.');
    end

    if den <= 0
        error('mean_freq:zeroPower', 'Total power is zero.');
    end
    mnf = num / den;
end

% ---------------------------------------------------------------------
function [f, P] = check_spectrum(f, P)
    if ~isvector(f) || ~isvector(P) || numel(f) ~= numel(P)
        error('mean_freq:size', 'f and P must be vectors of the same length.');
    end
    if numel(f) < 3
        error('mean_freq:short', 'At least 3 frequency bins are needed.');
    end
    f = f(:);  P = P(:);
    if any(P < 0)
        error('mean_freq:negative', 'P must be a power spectrum (P >= 0).');
    end
    df = diff(f);
    if any(df <= 0) || max(abs(df - df(1))) > 1e-6 * df(1)
        error('mean_freq:spacing', 'f must be increasing and equally spaced.');
    end
end

function A = trap_rule(x, y)
% Composite trapezoid: h/2 * (y1 + 2*y2 + ... + 2*y(n-1) + yn)
    h = x(2) - x(1);
    A = h/2 * (y(1) + 2*sum(y(2:end-1)) + y(end));
end

function A = simpson_rule(x, y)
% Composite Simpson's 1/3 rule: h/3 * (y1 + 4*odd + 2*even + yn).
% Simpson needs an even number of intervals.  If the count is odd, the
% last interval is added with the trapezoid rule.
    h = x(2) - x(1);
    n = numel(y) - 1;                       % number of intervals
    if mod(n, 2) == 1
        A = simpson_rule(x(1:end-1), y(1:end-1)) + h/2 * (y(end-1) + y(end));
        return
    end
    A = h/3 * (y(1) + 4*sum(y(2:2:end-1)) + 2*sum(y(3:2:end-2)) + y(end));
end
