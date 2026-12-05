function P = fatigue_params()
%FATIGUE_PARAMS  All settings of the fatigue pipeline in one place.
%   P = fatigue_params() returns a struct used by build_features.m, the
%   analysis scripts and the EMG Fatigue Monitor app, so every part of the
%   project processes the EMG the same way.

    here = fileparts(mfilename('fullpath'));
    P.proj    = fileparts(here);                                  % FINAL PROJECT folder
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
    P.winSec   = 2;             % window length (s) = one metronome beat at 30 bpm (half an up-and-down cycle); confirmed best in Step N0
    P.overlap  = 0.5;           % 50% overlap -> one window per second
    P.baseSec  = 20;            % baseline period for the relative features (s)
    P.mvcWin   = 0.5;           % moving-RMS window for the MVC reference (s)
    P.flatRMS  = 1e-7;          % windows with RMS below this (V) count as a flat sensor
    P.minCoverage = 0.9;        % trials whose EMG covers less of the labeled time are excluded

    P.featNames = {'MNF', 'MDF', 'RMS', 'RMSmvc', 'MNFrel', 'MDFrel', 'RMSrel'};

    % extra features (Step 3b, lib/window_features2.m)
    P.welchSec   = 0.5;         % Welch segment length inside each 2 s window (s)
    P.feat2Names = {'MNFw', 'MDFw', 'FI5', 'BR', 'SpEnt', 'WL', 'ZC'};
    % relative versions (vs the first P.baseSec): MNFw, MDFw, ZC in % of start;
    % FI5, BR, WL as log(value / start); SpEnt as value - start
    P.feat2Rel   = {'pct', 'pct', 'log', 'log', 'diff', 'log', 'pct'};
    P.feat2Dir   = 'features_v2';    % folder under the project for the v2 table

    % classifier (Step 3) and app (Step 4)
    P.clf.featSmoothSec = 15;           % trailing mean of the EMG inputs (s), causal
    P.clf.voteSec       = 15;           % trailing mean of the model output (s), causal (probabilities in N6/N6b and the app)
    P.clf.kGrid         = [15 45 135 405];% k-NN neighbor counts (old model search, archived; not used now)
    P.clf.knnStep       = 3;            % keep every 3rd training window when fitting (neighboring windows overlap 50%)
    P.clf.levels        = [0 1 2];      % reported fatigue levels
    P.clf.tauGrid       = [0.02 0.05 0.1 0.2 0.5 1];   % state-filter exponents (Step 3b, archived; not used now)
    P.clf.histSec       = 60;           % for lib/emg_history.m (Step 3d, archived; not used now)

    % cycle-locked features (new objective, Step N0, lib/detect_cycles.m, lib/cycle_features.m)
    % One movement cycle (up + down) lasts about 4 s at the 30 bpm metronome, but the pilot
    % on subjects 1 and 7 showed 2.4-4 s in single-joint trials and 5-8 s in compound ones,
    % so the period is estimated per trial and each burst is found from the envelope.
    P.cyc.envLP      = 2;            % low-pass cut-off of the rectified target EMG (Hz)
    P.cyc.envFs      = 20;           % envelope sampling rate for the period search (Hz)
    P.cyc.periodLim  = [1.5 9];      % allowed movement period (s)
    P.cyc.minDist    = 0.6;          % minimum burst distance, as a fraction of the period
    P.cyc.normSec    = 30;           % running median used to normalize the envelope (s)
    P.cyc.minProm    = 0.3;          % minimum burst prominence on the normalized envelope
    P.cyc.winSec     = 1;            % analysis window centered on each burst peak (s)
    P.cyc.baseN      = 5;            % first bursts as reference (not used: Step N0 uses the first 15 s instead)
    P.cyc.slideSec   = [2 4];        % sliding windows (s) kept for comparison, 50% overlap
    P.cyc.idxNames   = {'MNF', 'MDF', 'FI5', 'RMS'};
    P.cyc.dir        = 'features_v3';
end
