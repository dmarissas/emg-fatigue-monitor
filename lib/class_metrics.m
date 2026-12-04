function m = class_metrics(y, yhat, levels)
%CLASS_METRICS  Confusion matrix, balanced accuracy and macro-F1.
%   m = class_metrics(y, yhat, levels) returns
%     m.C        K x K counts, rows = true level, columns = predicted
%     m.recall   per class (sensitivity)
%     m.prec     per class (precision)
%     m.f1       per class
%     m.BA       balanced accuracy = mean recall (chance = 1/K)
%     m.F1       macro-F1 = mean F1
%     m.acc      plain accuracy

    K = numel(levels); C = zeros(K);
    for i = 1:K
        for j = 1:K
            C(i, j) = sum(y == levels(i) & yhat == levels(j));
        end
    end
    tp = diag(C)';
    rec = tp./max(sum(C, 2)', 1);
    pre = tp./max(sum(C, 1), 1);
    f1 = 2*pre.*rec./max(pre + rec, eps);
    m.C = C; m.recall = rec; m.prec = pre; m.f1 = f1;
    m.BA = mean(rec); m.F1 = mean(f1); m.acc = sum(tp)/max(sum(C(:)), 1);
end
