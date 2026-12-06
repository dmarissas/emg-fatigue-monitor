function mdl = kmeans_fit(X, names, P)
%KMEANS_FIT  Two fatigue states without labels (the final warning model).
%   mdl = kmeans_fit(X, names, P) standardises the inputs X (n x d, one row
%   per window; names = input names from lib/clf_inputs.m) and splits them
%   into two groups with k-means (5 replicates). No label and no trial end
%   is used. The group whose centre has the lower target MNF (T_MNFrel) is
%   called "fatigued", the other "fresh".
%
%   mdl fields
%     mu, sd       standardisation (from X)
%     C            2 x d centres in standardised units, row 1 = fresh, row 2 = fatigued
%     Craw         the same centres in input units (for reports)
%     inputNames   names of the inputs
%   Score new windows with lib/kmeans_score.m.

    if nargin < 3, P = fatigue_params(); end %#ok<NASGU>
    iM = find(strcmp(names, 'T_MNFrel'));
    assert(numel(iM) == 1, 'kmeans_fit: input T_MNFrel is needed to name the states');
    mdl.mu = mean(X, 1); mdl.sd = std(X, 0, 1); mdl.sd(mdl.sd == 0) = 1;
    Z = (X - mdl.mu)./mdl.sd;
    [~, C] = kmeans(Z, 2, 'Replicates', 5, 'MaxIter', 500);
    [~, ord] = sort(C(:, iM), 'descend');            % higher target MNF first = fresh
    mdl.C = C(ord, :);
    mdl.Craw = mdl.C.*mdl.sd + mdl.mu;
    mdl.inputNames = names;
end
