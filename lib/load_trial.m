function D = load_trial(s, tr, P)
%LOAD_TRIAL  Raw EMG and fatigue labels of one Cerqueira trial.
%   D = load_trial(s, tr, P) reads subject s, trial tr and returns:
%     D.t      time (s), column vector
%     D.emg    raw EMG (V), one column per muscle in the order of P.short
%              (BB, DA, DM, DP)
%     D.fs     sampling rate (Hz)
%     D.side   'R' or 'L';  D.si = 1 (right) or 2 (left)
%     D.target index of the trial's target muscle
%     D.labT, D.lab  fatigue label time stamps (s) and levels (0/1/2),
%              with repeated time stamps removed
%
%   Rows after the first NaN or after the first time stamp that does not
%   increase are dropped (some files end with an all-zero padding row).

    f = fullfile(P.emgDir, sprintf('subject_%d', s), sprintf('trial_%d.csv', tr));
    fid = fopen(f); hdr = strsplit(fgetl(fid), ','); fclose(fid);
    T = readmatrix(f, 'NumHeaderLines', 1);

    chan = zeros(1, 4); side = '';
    for c = 2:2:size(T, 2)
        nm = regexp(hdr{c}, '^\s*([RL])\s+(BICEPS|DELTOID \w+)', 'tokens', 'once');
        chan(strcmp(P.muscles, nm{2})) = c;
        side = nm{1};
    end
    assert(all(chan > 0), 'S%d T%d: not all four muscles found', s, tr);

    t = T(:, chan(1) - 1);
    bad = find(any(isnan(T(:, chan)), 2) | [false; diff(t) <= 0], 1);
    if isempty(bad), nValid = numel(t); else, nValid = bad - 1; end

    D.t = t(1:nValid);
    D.emg = T(1:nValid, chan);
    D.fs = 1/median(diff(D.t));
    D.side = side;
    D.si = find('RL' == side);
    D.target = P.targetOf(tr);

    L = readmatrix(fullfile(P.labDir, sprintf('subject_%d', s), sprintf('Trial_%d.csv', tr)), ...
        'NumHeaderLines', 1);
    [D.labT, iu] = unique(L(:,1), 'last');   % a few label files repeat a time stamp
    D.lab = L(iu, 2);
end
