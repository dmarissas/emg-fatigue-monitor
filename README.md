# EMG Fatigue Monitor: warning before exhaustion from surface EMG

MATLAB code for an NCKU Medical Computer final project (2026). The goal is to warn a person **before exhaustion** (task failure) from surface EMG, including during an exercise the model has never seen. The code ends in an App Designer app, the **EMG Fatigue Monitor**, that replays a recording as if it were live.

## Main result

Dataset: Cerqueira et al. (2024), 13 healthy adults, 12 dynamic arm trials each (6 movements × 2 arms), every trial to exhaustion; 4 muscles at 1259 Hz. 145 trials used.

The model is ridge logistic regression on 22 EMG inputs: the target muscle plus the mean of the three helper muscles, relative to the trial's first 20 s and averaged over the last 15 s. Elapsed time is never an input. Every second it gives the probability that exhaustion is less than 60 s away. Scores are per subject (leave one subject out).

| Test | EMG | Time-based reference | Per-subject difference |
|---|---|---|---|
| Known exercise (EMG + exercise vs time + exercise) | AUC 0.73 | 0.72 | −0.025, p = 0.12 (equal) |
| **New exercise** (leave one movement type and one subject out) | **AUC 0.71** | **0.52** | **+0.19 [0.12, 0.27], p = 0.0005, EMG better in 12 of 13** |

With a known exercise, EMG warns as well as a timer that knows that exercise's typical duration. On an exercise it has never seen, EMG still works while the timer drops to chance.

## Requirements

- MATLAB R2026a (the `.mlapp` was saved with R2026a; the code version of the app and the analysis scripts should run on recent releases)
- Signal Processing Toolbox, Statistics and Machine Learning Toolbox

## Data (not included)

Download the dataset from Zenodo (record 14182446, CC BY 4.0): Cerqueira SM, Vilas Boas R, Figueiredo J, Santos CP (2024), *Sensors* 24(24):8081. Unzip it so the folders are:

```
data/cerqueira/emg/sEMG_data/subject_<N>/trial_<T>.csv
data/cerqueira/emg/sEMG_data/subject_<N>/MVC/subject_<N>_MVC_<side>_<MUSCLE>.csv
data/cerqueira/labels/self_perceived_fatigue_index/subject_<N>/Trial_<T>.csv
```

Paths are set in `lib/fatigue_params.m`. Create the output folders once: `results/figures/`.

## Run the app

The trained model `app/exhaustion_model.mat` is included, so the app needs only the raw data.

```matlab
cd app
EMGFatigueMonitorApp        % App Designer version
% or: EMG_Fatigue_Monitor   % the same app written in code
```

Choose a subject and trial, model "held-out (honest)", speed x5, then Load and Play. In held-out mode each recording is scored by a model trained without that subject and without that movement type, so the demo shows the honest new-exercise result. Example: subject 5, trial 5 (biceps curl) gives an alarm at 125 s, 66 s before exhaustion.

## Run the analysis

From the project folder, `matlab -batch "<script>"`, in this order:

| Order | Script | Output |
|---|---|---|
| 1 | `build_features.m` | `features/` (MNF, MDF, RMS per 2 s window) |
| 2 | `build_features_v2.m` | `features_v2/` (extra spectral and time features) |
| 3 | `build_cycle_features.m` | `features_v3/` (repetitions, per-window indices) |
| 4 | `analysis_descriptive.m`, `analysis_fatigue_phases.m` | Step 2 and 2b (F1–F5, F19) |
| 5 | `analysis_stepN0_reliability.m` … `analysis_stepN4_jasa.m` | supporting steps N0–N4 (F22–F26) |
| 6 | `classify_exhaustion.m` | **N6: known exercise (F28)** |
| 7 | `classify_exhaustion_newex.m` | **N6b: new exercise (F29)** |
| 8 | `save_exhaustion_model.m` | `app/exhaustion_model.mat` |
| 9 | `test_app_logic.m` | the app reproduces N6b exactly |
| 10 | `make_app_layout.m`, then `test_mlapp.m` | layout table of the app; the `.mlapp` opens and runs |
| — | `classify_svm.m`, `classify_by_exercise.m`, `analysis_3class_errors.m` | earlier self-report classifier (for reference) |

Each script writes a printout to `results/<step>.txt` and its figure to `results/figures/`. The rules of every analysis were fixed before it ran and are written in each script's header comment.

## Folders

| Folder | Contents |
|---|---|
| root | analysis, build and test scripts |
| `lib/` | shared functions; all settings in `lib/fatigue_params.m` |
| `app/` | app logic `fm_*.m`, `EMG_Fatigue_Monitor.m`, `EMGFatigueMonitorApp.mlapp`, `exhaustion_model.mat` |
