function mdl = lda_train(X, y, levels)
%LDA_TRAIN  Linear discriminant analysis with shrinkage, written by hand.
%   mdl = lda_train(X, y, levels) standardises X with the training mean and
%   SD, estimates one mean per class and a shared (pooled within-class)
%   covariance, and shrinks that covariance toward a scaled identity with
%   the Ledoit-Wolf formula (no tuning needed). Priors are equal, so no
%   class is favoured; this suits balanced accuracy.
%
%   mdl fields: mu, sd (standardisation), levels, M (classes x features,
%   standardised means), Sinv (inverse shrunk covariance), lambda
%   (shrinkage 0..1), W and b (linear scores: g = Z*W + b).

    mdl.levels = levels(:)';
    mdl.mu = mean(X, 1);
    mdl.sd = std(X, 0, 1); mdl.sd(mdl.sd == 0) = 1;
    Z = (X - mdl.mu)./mdl.sd;
    [n, p] = size(Z); K = numel(levels);

    M = zeros(K, p); R = zeros(n, p);
    for c = 1:K
        s = y == levels(c);
        M(c, :) = mean(Z(s, :), 1);
        R(s, :) = Z(s, :) - M(c, :);           % within-class residuals
    end
    S = (R'*R)/n;

    % Ledoit-Wolf shrinkage toward (trace(S)/p) * I
    m = trace(S)/p;
    d2 = norm(S - m*eye(p), 'fro')^2;
    b2bar = (sum(sum(R.^2, 2).^2) - n*norm(S, 'fro')^2)/n^2;
    lambda = 0;
    if d2 > 0, lambda = min(max(b2bar/d2, 0), 1); end
    Ss = (1 - lambda)*S + lambda*m*eye(p);

    mdl.M = M;
    mdl.Sinv = inv(Ss);
    mdl.lambda = lambda;
    mdl.W = mdl.Sinv*M';                        % p x K
    mdl.b = -0.5*sum((M*mdl.Sinv).*M, 2)' + log(1/K);
end
