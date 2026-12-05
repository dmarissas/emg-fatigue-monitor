function mdl = fit_model(spec, X, y, levels, wExtra)
%FIT_MODEL  Train one classifier from MODEL_GRID on inputs X and levels y.
%   mdl = fit_model(spec, X, y, levels, wExtra)
%     spec    one entry of MODEL_GRID (fields family, name, opt)
%     X       n x p inputs (EMG only), y n x 1 levels, levels e.g. [0 1 2]
%     wExtra  optional n x 1 row weights that multiply the balanced class
%             weights (Step N8 personalised model); used by LogisticL2 and
%             Forest only. Default: all ones.
%   Every family uses equal class priors or balanced class weights, so no
%   level is favoured because it has more windows. Inputs are standardised
%   with the training mean and SD where the method is sensitive to scale.
%   Use PREDICT_MODEL to get class probabilities.

    levels = levels(:)'; K = numel(levels);
    mdl.spec = spec; mdl.levels = levels;
    mdl.mu = mean(X, 1); mdl.sd = std(X, 0, 1); mdl.sd(mdl.sd == 0) = 1;
    Z = (X - mdl.mu)./mdl.sd;
    cnt = arrayfun(@(c) sum(y == c), levels);
    w = zeros(size(y));
    for c = 1:K, w(y == levels(c)) = numel(y)/(K*max(cnt(c), 1)); end   % balanced weights, mean 1
    hasExtra = nargin >= 5 && ~isempty(wExtra);
    if hasExtra
        assert(any(strcmp(spec.family, {'LogisticL2', 'Forest'})), 'fit_model: wExtra only for LogisticL2 and Forest');
        w = w.*wExtra(:);
    end
    o = spec.opt;
    switch spec.family
        case 'LDA-hand'
            mdl.m = lda_train(X, y, levels);
        case 'Discr'
            mdl.m = fitcdiscr(Z, y, 'DiscrimType', o.type, 'Prior', 'uniform', 'ClassNames', levels);
        case 'NB'
            mdl.m = fitcnb(Z, y, 'DistributionNames', o.dist, 'Prior', 'uniform', 'ClassNames', levels);
        case 'Logistic'
            mdl.m = fitmnr(Z, categorical(y, levels, 'Ordinal', true), 'ModelType', o.type, 'Weights', w);
        case 'LogisticL2'
            % two classes only: logistic regression with a small ridge penalty (o.lambda),
            % stable when the inputs are strongly correlated (Step 3g)
            assert(K == 2, 'LogisticL2 is for two classes');
            mdl.m = fitclinear(Z, y, 'Learner', 'logistic', 'Regularization', 'ridge', 'Lambda', o.lambda, ...
                'Weights', w, 'ClassNames', levels, 'Solver', 'lbfgs');
        case 'kNN'
            mdl.m = fitcknn(Z, y, 'NumNeighbors', o.k, 'Prior', 'uniform', 'ClassNames', levels);
        case 'Tree'
            mdl.m = fitctree(Z, y, 'MaxNumSplits', o.splits, 'MinLeafSize', 50, 'Prior', 'uniform', 'ClassNames', levels);
        case 'Forest'
            t = templateTree('MinLeafSize', o.leaf, 'NumVariablesToSample', ceil(sqrt(size(X, 2))), 'Reproducible', true);
            if hasExtra
                % per-class weights are rescaled to the uniform prior by fitcensemble, so the
                % balanced part of w has no extra effect; wExtra shifts weight between rows
                mdl.m = fitcensemble(Z, y, 'Method', 'Bag', 'NumLearningCycles', o.nTrees, 'Learners', t, ...
                    'Prior', 'uniform', 'ClassNames', levels, 'Weights', w);
            else
                mdl.m = fitcensemble(Z, y, 'Method', 'Bag', 'NumLearningCycles', o.nTrees, 'Learners', t, ...
                    'Prior', 'uniform', 'ClassNames', levels);
            end
        case 'Boost'
            t = templateTree('MaxNumSplits', o.splits, 'Reproducible', true);
            mdl.m = fitcensemble(Z, y, 'Method', 'AdaBoostM2', 'NumLearningCycles', o.cycles, 'LearnRate', o.rate, ...
                'Learners', t, 'Prior', 'uniform', 'ClassNames', levels);
        case 'SVM'
            % kernel width sqrt(p) on standardised inputs (gamma = 1/p); 'auto' is a random heuristic and was unstable
            t = templateKernel('Learner', 'logistic', 'KernelScale', sqrt(size(X, 2)), 'Lambda', o.lambda);
            mdl.m = fitcecoc(Z, y, 'Learners', t, 'Prior', 'uniform', 'ClassNames', levels);
        case 'SVMlin'
            % true linear support vector machine (hinge loss, SMO solver) on standardised inputs
            % (Step 3h); o.C = box constraint. One-vs-one for 3 levels, one SVM for 2.
            % (fitclinear's dual solver was tried and gave unstable results at large C.)
            t = templateSVM('KernelFunction', 'linear', 'BoxConstraint', o.C, 'Standardize', false, ...
                'CacheSize', 'maximal');
            mdl.m = fitcecoc(Z, y, 'Learners', t, 'Coding', 'onevsone', 'Prior', 'uniform', 'ClassNames', levels);
        case 'SVMrbf'
            % true RBF-kernel support vector machine (hinge loss, SMO solver) on standardised inputs
            % (Step 3h). Kernel width sqrt(p) (gamma = 1/p), the same fixed rule as the 'SVM' model
            % above; o.C = box constraint. One-vs-one for 3 levels, one SVM for 2.
            t = templateSVM('KernelFunction', 'gaussian', 'KernelScale', sqrt(size(X, 2)), ...
                'BoxConstraint', o.C, 'Standardize', false, 'CacheSize', 'maximal');
            mdl.m = fitcecoc(Z, y, 'Learners', t, 'Coding', 'onevsone', 'Prior', 'uniform', 'ClassNames', levels);
        case 'Net'
            mdl.m = fitcnet(Z, y, 'LayerSizes', o.layers, 'Lambda', o.lambda, 'Weights', w, 'ClassNames', levels, ...
                'IterationLimit', 500);
        otherwise
            error('fit_model: unknown family %s', spec.family);
    end
end
