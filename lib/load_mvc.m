function [mvc, fsUsed] = load_mvc(s, P)
%LOAD_MVC  MVC reference amplitude of every muscle of one subject.
%   [mvc, fsUsed] = load_mvc(s, P) returns a 2 x 4 matrix (row 1 = right,
%   row 2 = left; columns BB, DA, DM, DP) with the peak of a P.mvcWin-second
%   moving RMS of the filtered MVC recording, in volts. fsUsed holds each
%   file's sampling rate, which differs between files (1259, 1923 or 2146 Hz).

    sides = 'RL';
    mvc = nan(2, 4); fsUsed = nan(2, 4);
    for si = 1:2
        for m = 1:4
            f = fullfile(P.emgDir, sprintf('subject_%d', s), 'MVC', ...
                sprintf('subject_%d_MVC_%s_%s.csv', s, sides(si), P.mvcTag{m}));
            if ~exist(f, 'file'), warning('missing MVC file %s', f); continue; end
            M = readmatrix(f, 'NumHeaderLines', 1);
            t = M(:,1); x = M(:,2); ok = ~isnan(x);
            fs = 1/median(diff(t(ok)));
            y = bandfilt(x(ok), fs, P.band, P.notch);
            mvc(si, m) = max(sqrt(movmean(y.^2, round(P.mvcWin*fs))));
            fsUsed(si, m) = fs;
        end
    end
end
