function P = fatigue_params()
%FATIGUE_PARAMS  All settings of the fatigue pipeline in one place.
%   P = fatigue_params() returns a struct used by build_features.m, the
%   analysis scripts and the EMG Fatigue Monitor app, so every part of the
%   project processes the EMG the same way.

    here = fileparts(mfilename('fullpath'));
    P.proj    = fileparts(here);                                  % project folder
    P.root    = fullfile(P.proj, 'data', 'cerqueira');
    % if this folder has no data/cerqueira of its own (e.g. a copy of the code
    % placed next to the project), use the one in the folder one level up
    up = fullfile(fileparts(P.proj), 'data', 'cerqueira');
    if ~isfolder(P.root) && isfolder(up), P.root = up; end
    P.emgDir  = fullfile(P.root, 'emg', 'sEMG_data');
    P.labDir  = fullfile(P.root, 'labels', 'self_perceived_fatigue_index');
    P.featDir = fullfile(P.proj, 'features');
    P.resDir  = fullfile(P.proj, 'results');
    P.figDir  = fullfile(P.proj, 'results', 'figures');

    P.muscles  = {'BICEPS', 'DELTOID ANTERIOR', 'DELTOID MEDIUS', 'DELTOID POSTERIOR'};
    P.mvcTag   = {'BICEPS', 'DELTOID_ANTERIOR', 'DELTOID_MEDIUS', 'DELTOID_POSTERIOR'};
    P.short    = {'BB', 'DA', 'DM', 'DP'};
    P.longName = {'Biceps brachii', 'Anterior deltoid', 'Medial deltoid', 'Posterior deltoid'};
    P.targetOf = [2 2 4 4 1 1 3 3 2 2 4 4];    % target muscle of trials 1..12 (index into muscles)

    P.band     = [20 450];      % band-pass (Hz)
    P.notch    = [48 52];       % band-stop for 50 Hz mains (data recorded in Portugal)
    P.winSec   = 2;             % window length (s) = one metronome beat at 30 bpm (half an up-and-down cycle)
    P.overlap  = 0.5;           % 50% overlap -> one window per second
    P.baseSec  = 20;            % baseline period for the relative features (s)
    P.mvcWin   = 0.5;           % moving-RMS window for the MVC reference (s)
    P.flatRMS  = 1e-7;          % windows with RMS below this (V) count as a flat sensor
    P.minCoverage = 0.9;        % trials whose EMG covers less of the labeled time are excluded

    P.featNames = {'MNF', 'MDF', 'RMS', 'RMSmvc', 'MNFrel', 'MDFrel', 'RMSrel'};

    % warning model and app
    P.clf.finalSet      = 'all';        % inputs of the final model: 8 EMG inputs (lib/clf_inputs.m)
    P.clf.featSmoothSec = 15;           % trailing mean of the EMG inputs (s), causal
    P.clf.voteSec       = 15;           % trailing mean of the model output (s), causal
    P.clf.knnStep       = 3;            % keep every 3rd training window when fitting (neighboring windows overlap 50%)
end
