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
    check_files(s, tr, P);
    D = load_trial(s, tr, P);
    D.mvc = load_mvc(s, P);
    D.subject = s; D.trial = tr; D.type = ceil(tr/2);
    names = {'shoulder flexion', 'shoulder extension', 'biceps curl', 'shoulder abduction', ...
        'compound (anterior)', 'compound (posterior)'};
    D.typeName = sprintf('%s (target %s)', names{D.type}, P.short{D.target});
end

function check_files(s, tr, P)
%CHECK_FILES  Stops with a clear message if the trial's raw data is missing.
%   Only a few demo trials ship with the project; the full dataset is ~13 GB.
    subj = sprintf('subject_%d', s);
    need = {fullfile(P.emgDir, subj, sprintf('trial_%d.csv', tr)), 'EMG recording'
            fullfile(P.emgDir, subj, 'MVC'),                        'MVC recordings'
            fullfile(P.labDir, subj, sprintf('Trial_%d.csv', tr)),  'label file'};
    have = [isfile(need{1, 1}), isfolder(need{2, 1}), isfile(need{3, 1})];
    if all(have), return; end

    % list the trials that are available, so the user knows what to pick
    f = dir(fullfile(P.emgDir, 'subject_*', 'trial_*.csv'));
    av = zeros(0, 2);
    for k = 1:numel(f)
        [~, sub] = fileparts(f(k).folder);
        av(end+1, :) = [sscanf(sub, 'subject_%d'), sscanf(f(k).name, 'trial_%d.csv')]; %#ok<AGROW>
    end
    av = sortrows(av);
    if isempty(av)
        avTxt = 'none';
    else
        avTxt = strjoin(compose('Subject %d, Trial %d', av), '; ');
    end
    error('fm:missingData', ['No data for Subject %d, Trial %d (missing: %s).\n\n' ...
        'This folder only includes these trials: %s.\n\n' ...
        'For other trials, download the full Cerqueira 2024 dataset ' ...
        '(Zenodo, doi:10.5281/zenodo.14182446) into data/cerqueira/ with the same folder layout.'], ...
        s, tr, strjoin(need(~have, 2), ', '), avTxt);
end
