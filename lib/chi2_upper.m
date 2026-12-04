function p = chi2_upper(x, df)
%CHI2_UPPER  Upper-tail p-value of the chi-square distribution (no toolbox).
%   p = chi2_upper(x, df) returns P(X >= x) for X ~ chi-square with df
%   degrees of freedom, using the regularised incomplete gamma function
%   from base MATLAB. Used for the Friedman test.

    p = gammainc(x/2, df/2, 'upper');
end
