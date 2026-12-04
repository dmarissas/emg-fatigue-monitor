function P = fm_params()
%FM_PARAMS  Settings for the EMG Fatigue Monitor app.
%   P = fm_params() puts the project's lib folder on the path and returns
%   lib/fatigue_params.m plus the app's display settings in P.app, so the
%   app processes the EMG exactly as the analysis did.

    here = fileparts(mfilename('fullpath'));
    lib = fullfile(fileparts(here), 'lib');
    if ~contains([pathsep path pathsep], [pathsep lib pathsep]), addpath(lib); end
    P = fatigue_params();
    P.app.modelFile = fullfile(here, 'exhaustion_model.mat');
    P.app.envFc     = 4;     % envelope low-pass for the EMG display (Hz)
    P.app.emgShowSec = 10;   % seconds of EMG shown in the live EMG panel
end
