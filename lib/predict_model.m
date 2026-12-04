function [yhat, post] = predict_model(mdl, X)
%PREDICT_MODEL  Level and class probabilities from a FIT_MODEL model.
%   [yhat, post] = predict_model(mdl, X) returns the most likely level of
%   each row and an n x K table of class probabilities (columns in the
%   order of mdl.levels, rows sum to 1).
%   AdaBoost and the SVMs give scores, not probabilities; they are
%   turned into probabilities with a softmax so they can be averaged over
%   time (soft vote).

    Z = (X - mdl.mu)./mdl.sd;
    switch mdl.spec.family
        case 'LDA-hand'
            [~, post] = lda_predict(mdl.m, X);
        case 'Logistic'
            [~, post] = predict(mdl.m, Z);
        case 'Boost'
            [~, s] = predict(mdl.m, Z);
            post = softmax_rows(s);
        case {'SVM', 'SVMlin', 'SVMrbf'}
            [~, negLoss] = predict(mdl.m, Z);
            post = softmax_rows(negLoss);
        otherwise
            [~, post] = predict(mdl.m, Z);
    end
    post = double(post);
    post(~isfinite(post)) = 0;
    s = sum(post, 2); bad = s <= 0;
    post(bad, :) = 1/size(post, 2); s(bad) = 1;
    post = post./s;
    [~, c] = max(post, [], 2);
    yhat = reshape(mdl.levels(c), [], 1);
end

function p = softmax_rows(s)
    s = s - max(s, [], 2);
    p = exp(s)./sum(exp(s), 2);
end
