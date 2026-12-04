function D = fm_load_trial(s, tr, P)
%FM_LOAD_TRIAL  One Cerqueira recording for the EMG Fatigue Monitor app.
%   D = fm_load_trial(s, tr) reads subject s (1..13), trial tr (1..12) with
%   lib/load_trial.m and adds the subject's MVC reference (lib/load_mvc.m),
%   so FM_PREPARE has everything it needs. Extra fields:
%     D.subject, D.trial, D.type   movement type ceil(tr/2), 1..6
%     D.typeName                   e.g. 'shoulder flexion (target DA)'
%     D.mvc                        2 x 4 MVC RMS (V), rows right/left
%   The self-report labels (D.labT, D.lab) are loaded too but the app does
%   not use them for the warning.

    if nargin < 3, P = fm_params(); end
    D = load_trial(s, tr, P);
    D.mvc = load_mvc(s, P);
    D.subject = s; D.trial = tr; D.type = ceil(tr/2);
    names = {'shoulder flexion', 'shoulder extension', 'biceps curl', 'shoulder abduction', ...
        'compound (anterior)', 'compound (posterior)'};
    D.typeName = sprintf('%s (target %s)', names{D.type}, P.short{D.target});
end
