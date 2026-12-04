function [yhat, post] = lda_predict(mdl, X)
%LDA_PREDICT  Class and posterior probabilities from an LDA_TRAIN model.
%   [yhat, post] = lda_predict(mdl, X) returns the predicted level of each
%   row of X and the posterior probability of each class (n x K).

    Z = (X - mdl.mu)./mdl.sd;
    g = Z*mdl.W + mdl.b;
    [~, c] = max(g, [], 2);
    yhat = mdl.levels(c)';
    if nargout > 1
        g = g - max(g, [], 2);
        post = exp(g)./sum(exp(g), 2);
    end
end
