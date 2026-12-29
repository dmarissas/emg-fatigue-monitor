function s = kmeans_score(mdl, X)
%KMEANS_SCORE  Fatigue score of each window from a KMEANS_FIT model.
%   s = kmeans_score(mdl, X) returns, for every row of X, how close the
%   window is to the fatigued centre relative to the fresh one:
%       s = d_fresh / (d_fresh + d_fatigued)      (0 to 1)
%   0.5 is the border between the two states; above 0.5 the window is
%   nearer the fatigued centre. Distances are Euclidean in standardised
%   units. Each row is scored on its own, so the score is causal.

    Z = (X - mdl.mu)./mdl.sd;
    % Euclidean distance to each centre (base MATLAB, no toolbox needed)
    d = [sqrt(sum((Z - mdl.C(1, :)).^2, 2)), sqrt(sum((Z - mdl.C(2, :)).^2, 2))];
    s = d(:, 1)./(d(:, 1) + d(:, 2));
end
