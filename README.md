# EMG Fatigue Monitor: warning before exhaustion from surface EMG

NCKU Medical Computer final project. Team: [names]

**Goal:** warn before exhaustion (task failure) from surface EMG, also for exercises the model has never seen.

**Dataset:** Cerqueira et al. 2024 (Sensors 24:8081). 13 subjects, 12 dynamic arm trials each (6 movements × 2 arms), all to exhaustion. Four muscles (biceps brachii BB, anterior deltoid DA, medial deltoid DM, posterior deltoid DP) recorded at 1259 Hz.

**Main result** (`results/stepN6b_newex.txt`): for an exercise the model has never seen, the EMG warning reaches a per-subject AUC of 0.708. Elapsed time reaches 0.518 (D +0.190, 95% CI [+0.116, +0.269], exact sign-flip p = 0.0005; EMG better in 12 of 13 subjects). The alarm fires a median of 134 s before exhaustion: a "1–3 minutes left" warning.

## What is in this folder

| Folder / file | Contents |
|---|---|
| `lib/` | Shared functions: loading, filtering, features, model inputs, model |
| `app/` | The App Designer app (`EMGFatigueMonitorApp.mlapp`), the same app in code (`EMG_Fatigue_Monitor.m`), its logic (`fm_*.m`) and the trained model (`exhaustion_model.mat`) |
| `build_features.m`, `build_features_v2.m` | Build the feature tables from the raw data |
| `classify_exhaustion.m`, `classify_exhaustion_newex.m` | The two main analyses (known exercise, new exercise) |
| `save_exhaustion_model.m` | Trains the app model |
| `test_app_logic.m` | Checks that the app reproduces the analysis exactly |
| `features/`, `features_v2/` | Ready-made feature tables (all 13 subjects), so the analyses run without the raw data |
| `data/cerqueira/` | **One raw demo trial only** (subject 5, trial 5, with its MVC recordings and labels), for the app demo |
| `results/` | Printouts of the main analyses and the app tests; `figures/` holds the key figures |

The full raw dataset (about 13 GB) is not included. To rebuild everything from raw data, download the Cerqueira 2024 dataset and put it in `data/cerqueira/`, with the same folder layout as the demo trial: `emg/sEMG_data/subject_N/trial_M.csv`, `emg/sEMG_data/subject_N/MVC/`, `labels/self_perceived_fatigue_index/subject_N/`.

## Pipeline

```
raw EMG (4 muscles, 1259 Hz)                       lib/load_trial.m, lib/load_mvc.m
  -> filter: Butterworth band-pass 20-450 Hz
     + band-stop 48-52 Hz, zero-phase (filtfilt)   lib/bandfilt.m
  -> 2 s windows, 50% overlap (one per second)     lib/window_features.m
  -> per window and muscle:
       set A: MNF, MDF, RMS, RMS %MVC              lib/window_features.m, emg_spectrum.m, mean_freq.m, median_freq.m
       set B: Welch MNF/MDF, FI5, band ratio,
              spectral entropy, WL, ZC             lib/window_features2.m
  -> relative to the trial's own first 20 s        lib/trial_features.m
  -> 22 model inputs: target muscle + mean of the
     3 helper muscles, 15 s trailing mean          lib/clf_inputs.m ('all+v2')
  -> ridge logistic regression (lambda 1e-4,
     balanced class weights)                       lib/fit_model.m, lib/predict_model.m
  -> warning score (trained on "the trial ends within 60 s"),
     15 s trailing mean
  -> alarm when the score >= 0.5 (stays on)
```

Rules that hold everywhere:
- Elapsed time is never a model input.
- Means use only past data, so the app can run live.
- Testing is always on held-out subjects. In the main analysis, the held-out subject's exercise is also left out of training.

## Files

| File | What it does |
|---|---|
| `lib/fatigue_params.m` | All settings: paths, filter band, window length, feature names, model settings |
| `lib/load_trial.m` | Reads one trial: raw EMG of the 4 muscles, time, self-report labels |
| `lib/load_mvc.m` | MVC reference amplitude per muscle (for RMS as %MVC) |
| `lib/bandfilt.m` | Zero-phase band-pass + mains band-stop filter |
| `lib/emg_spectrum.m`, `mean_freq.m`, `median_freq.m` | Power spectrum of a window, and its mean and median frequency |
| `lib/window_features.m` | 2 s / 50% windows: MNF, MDF, RMS |
| `lib/window_features2.m` | Extra features per window (set B) |
| `lib/trial_features.m` | Features of one trial, all muscles, made relative to the first 20 s |
| `lib/emg_envelope.m`, `MA.m` | EMG envelope (used by the app display) |
| `lib/clf_inputs.m` | Builds the 22 model inputs with the 15 s trailing mean |
| `lib/fit_model.m`, `predict_model.m` | Fit and apply the model. The final model uses the 'LogisticL2' family (ridge logistic). The other families, and `lda_train.m` / `lda_predict.m`, were used in earlier comparisons. |
| `build_features.m` | Builds `features/features_all.mat` (set A) for all trials |
| `build_features_v2.m` | Builds `features_v2/features_v2.mat` (set B) |
| `classify_exhaustion.m` | Known exercise (Step N6): EMG + exercise type vs time + exercise type (figure F28) |
| `classify_exhaustion_newex.m` | New exercise (Step N6b, **main result**): leave one subject out × leave one movement type out (figure F29) |
| `save_exhaustion_model.m` | Fits the final model on all 13 subjects, plus 78 held-out models for fair demos; saves `app/exhaustion_model.mat` |
| `test_app_logic.m` | Checks that the app gives exactly the N6b numbers and that live playback equals offline |
| `app/fm_params.m`, `fm_load_trial.m`, `fm_prepare.m`, `fm_step.m` | App logic: settings, load a recording, compute everything window by window, what to show at each second |

## How to run

Needs MATLAB R2026a (or close) with the Signal Processing Toolbox and the Statistics and Machine Learning Toolbox. Open MATLAB in this folder, or run from a terminal in this folder with `matlab -batch "name"`.

**With this folder as it is (no full dataset):**
1. **App demo:** open `app/EMGFatigueMonitorApp.mlapp` in App Designer and press Run. Choose subject 5, trial 5, press Load, then Play. The warning score rises and the alarm comes before the end of the recording.
2. `classify_exhaustion` writes `results/stepN6_exhaustion.txt` and F28.
3. `classify_exhaustion_newex` writes `results/stepN6b_newex.txt` and F29. Expected: per-subject AUC EMG 0.708 vs time 0.518, p = 0.0005.
4. `save_exhaustion_model` rewrites `app/exhaustion_model.mat` and `results/exhaustion_model_check.txt`.

**With the full dataset in `data/cerqueira/`:**
- `build_features`, then `build_features_v2`, rebuild the feature tables. This takes long, because they read all 13 GB.
- `test_app_logic` checks the app against the analysis on 6 trials. Its log from our run is `results/test_app_logic.txt`.

## Results and figures included

- **Printouts:**
  - `results/stepN6_exhaustion.txt` (known exercise);
  - `results/stepN6b_newex.txt` (new exercise, main result);
  - `results/exhaustion_model_check.txt` (app model);
  - `results/test_app_logic.txt` and `results/test_mlapp.txt` (app tests).
- **Figures:**
  - F28 known exercise;
  - F29 new exercise;
  - F30 app screenshots;
  - F32 App Designer app;
  - F37 pipeline flowchart of the whole project;
  - F41 flowchart of the final model only (F42 testing design, if present);
  - F38 alarm timing vs the self-report.
