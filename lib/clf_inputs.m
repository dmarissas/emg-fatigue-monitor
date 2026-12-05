function [X, names] = clf_inputs(Xfeat, target, t, trialId, setName, P, X2, smoothSec)
%CLF_INPUTS  Classifier input matrix for one feature set.
%   [X, names] = clf_inputs(Xfeat, target, t, trialId, setName, P, X2, smoothSec)
%     Xfeat    n x 28 window features from TRIAL_FEATURES (7 per muscle,
%              order P.featNames, muscles BB, DA, DM, DP)
%     target   n x 1 index of the trained muscle (1..4)
%     t        n x 1 elapsed time in the trial (s)
%     trialId  n x 1 trial grouping, rows sorted by time inside each trial
%              (the app passes ones(n,1))
%     setName  'time'         log of elapsed time only (baseline)
%              'target'       trained muscle: MNFrel, MDFrel, log RMSrel, log RMSmvc
%              'all'          'target' plus the mean of the three helper muscles
%              'all+time'     'all' plus log elapsed time
%              'v2'           extra features (needs X2), target and helper mean:
%                             MNFw, MDFw, FI5, BR, SpEnt, WL, ZC (relative to the
%                             first 20 s) plus log RMSmvc
%              'v2+time'      'v2' plus log elapsed time
%              'all+v2'       'all' plus the 14 relative extra features (EMG only)
%              'all+v2+time'  'all+v2' plus log time
%     X2       n x 56 extra features from TRIAL_FEATURES (W.X2); only needed
%              for the 'v2' sets
%     smoothSec optional length of the trailing input mean (s); default
%              P.clf.featSmoothSec (15 s). Step N8 also tries 30 and 60 s.
%
%   EMG inputs are averaged over the last P.clf.featSmoothSec seconds of
%   their own trial (trailing window, so only past data is used and the
%   app can compute the same thing live). RMS inputs and time are
%   log-transformed because they are skewed (trials last 62 to 1490 s).
%   Used by classify_exhaustion.m, classify_exhaustion_newex.m,
%   save_exhaustion_model.m, the app (app/fm_prepare.m) and the backup
%   self-report scripts (classify_svm.m, classify_by_exercise.m,
%   analysis_3class_errors.m). Note: the two log RMSmvc inputs are relative
%   to the MVC reference, not to the trial start.

    known = {'time', 'target', 'all', 'all+time', 'v2', 'v2+time', 'all+v2', 'all+v2+time'};
    if ~any(strcmp(setName, known))
        error('clf_inputs: unknown feature set "%s"', setName);
    end
    useOld  = any(strcmp(setName, {'target', 'all', 'all+time', 'all+v2', 'all+v2+time'}));
    useHelp = ~strcmp(setName, 'target');
    useV2   = any(strcmp(setName, {'v2', 'v2+time', 'all+v2', 'all+v2+time'}));
    useMVC  = any(strcmp(setName, {'v2', 'v2+time'}));
    useTime = any(strcmp(setName, {'time', 'all+time', 'v2+time', 'all+v2+time'}));
    if nargin >= 8 && ~isempty(smoothSec), P.clf.featSmoothSec = smoothSec; end
    n = numel(t);
    X = zeros(n, 0); names = {};

    % ---- original features ----
    nF = numel(P.featNames);
    colA = @(m, name) (m-1)*nF + find(strcmp(P.featNames, name));
    if useOld
        feats = {'MNFrel', 'MDFrel', 'RMSrel', 'RMSmvc'};
        isLog = [false false true true];
        lab = {'MNFrel', 'MDFrel', 'logRMSrel', 'logRMSmvc'};
        [TG, HP] = target_helper(Xfeat, target, colA, feats);
        TG = trailing_mean(TG, trialId, P); HP = trailing_mean(HP, trialId, P);
        TG(:, isLog) = log(TG(:, isLog)); HP(:, isLog) = log(HP(:, isLog));
        X = [X, TG]; names = [names, strcat('T_', lab)];
        if useHelp, X = [X, HP]; names = [names, strcat('H_', lab)]; end
    end

    % ---- extra features (already relative: % of start, log ratio or difference) ----
    if useV2
        if nargin < 7 || isempty(X2), error('clf_inputs: set "%s" needs X2', setName); end
        n2 = numel(P.feat2Names);
        colB = @(m, name) (m-1)*2*n2 + n2 + find(strcmp(P.feat2Names, name));   % relative block
        [TG, HP] = target_helper(X2, target, colB, P.feat2Names);
        TG = trailing_mean(TG, trialId, P); HP = trailing_mean(HP, trialId, P);
        X = [X, TG, HP];
        names = [names, strcat('T_', P.feat2Names, 'rel'), strcat('H_', P.feat2Names, 'rel')];
        if useMVC
            [TG, HP] = target_helper(Xfeat, target, colA, {'RMSmvc'});
            X = [X, log(trailing_mean(TG, trialId, P)), log(trailing_mean(HP, trialId, P))];
            names = [names, {'T_logRMSmvc', 'H_logRMSmvc'}];
        end
    end

    if useTime
        X = [X, log(max(t(:), 1))]; names = [names, {'log_time'}];
    end
end

function [TG, HP] = target_helper(Xs, target, col, feats)
% target muscle value and mean of the three helper muscles, per feature
    n = size(Xs, 1); J = numel(feats);
    TG = zeros(n, J); HP = TG;
    for j = 1:J
        for k = 1:4
            sel = target == k;
            if ~any(sel), continue; end
            TG(sel, j) = Xs(sel, col(k, feats{j}));
            others = setdiff(1:4, k);
            HP(sel, j) = mean(Xs(sel, arrayfun(@(m) col(m, feats{j}), others)), 2);
        end
    end
end

function Y = trailing_mean(X, trialId, P)
    k = max(1, round(P.clf.featSmoothSec/(P.winSec*(1 - P.overlap))));
    Y = X;
    [~, ~, g] = unique(trialId);
    for i = 1:max(g)
        r = g == i;
        Y(r, :) = movmean(X(r, :), [k-1 0], 1);
    end
end
