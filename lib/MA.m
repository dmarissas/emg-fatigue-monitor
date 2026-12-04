function ma = MA(data, n)
%MA  Moving average of a signal using an explicit for loop.
%   ma = MA(data, n) slides a window of n samples along DATA and returns
%   the mean of each window.  Only complete windows are used, so the output
%   has length(data)-n+1 samples.  Output sample k is the average of
%   data(k) ... data(k+n-1), so it belongs to input time index k+(n-1)/2
%   (the centre of the window).
%
%   Inputs : data - signal vector (row or column)
%            n    - window length in samples (integer, 1 <= n <= length)
%   Output : ma   - moving-averaged signal, same orientation as DATA
%
%   Note: the class version looped to length(Data)-(n+1), which drops the
%   last two complete windows.  The last valid start index is N-n+1.

    % ---- Check the inputs ----------------------------------------------
    if ~isvector(data)
        error('MA:notVector', 'DATA must be a vector.');
    end
    N = length(data);
    if ~isscalar(n) || n < 1 || n ~= round(n) || n > N
        error('MA:badLength', ...
              'n must be an integer between 1 and length(data) = %d.', N);
    end

    % ---- Moving average with a for loop ----------------------------------
    nOut = N - n + 1;                  % number of complete windows
    ma   = zeros(size(data(1:nOut)));  % preallocate, keep row/column shape
    for k = 1:nOut
        ma(k) = mean(data(k:k+n-1));   % average of the k-th window
    end
end
