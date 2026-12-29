# EMG Fatigue Monitor: a label-free warning before exhaustion from surface EMG

NCKU Medical Computer final project.

**Team**

| Name | Student ID |
|---|---|
| Delfina Amarissa Sumanang 鄧志美 | P86157210 |
| Timothy Adamentha Tarigan 唐廷安 | P86157244 |
| Habibah Dian Khalifah 柯雅妍 | P86157228 |

**Note:** the GitHub repository (<https://github.com/dmarissas/emg-fatigue-monitor>) holds only the code and this README. The feature table, the app model, the demo data, the results, the figures and the report are in the submitted ZIP file; the steps below assume that full folder.

**Goal:** warn before exhaustion (the moment a person can no longer continue an exercise) from surface EMG alone, without fatigue labels, also on an exercise the model has never seen.

**Dataset:** Cerqueira et al. 2024 (*Sensors* 24:8081). 13 adults, 12 dynamic arm trials each (6 movements × 2 arms), every trial to exhaustion. Four muscles (biceps brachii BB, anterior deltoid DA, medial deltoid DM, posterior deltoid DP) at 1259 Hz. 145 trials are used.

**Main result** (`results/final_warning.txt`): k-means finds a fresh and a fatigued state in the EMG without any labels. Tested on a person **and** an exercise the model never saw, the fatigue score ranks the last 60 s before exhaustion with a mean per-person AUC of **0.73** (0.60–0.88); all 13 people are above chance (0.5). The alarm (first entry into the fatigued state) fires in 81% of trials, a median 124 s before exhaustion (middle half 75–217 s), and is missing in 19% of trials: a "1–3 minutes left" warning, not a countdown.

## The model in five steps (every second, past data only, elapsed time never an input)

1. **Record:** 4 EMG channels (`lib/load_trial.m`, `lib/load_mvc.m`).
2. **Clean & cut:** band-pass 20–450 Hz + 48–52 Hz band-stop, zero-phase; 2 s windows, one per second (`lib/bandfilt.m`, `lib/window_features.m`).
3. **Fatigue features:** mean and median frequency (MNF, MDF), RMS and RMS % of maximum contraction, each as a percentage of the trial's own first 20 s; the target muscle and the mean of the 3 helper muscles; 15 s trailing mean → **8 inputs** (`lib/trial_features.m`, `lib/clf_inputs.m`).
4. **Two fatigue states, no labels:** k-means with 2 groups on the standardised 8 inputs (`lib/kmeans_fit.m`). No fatigue report and no trial end is used. The group whose centre has the lower target MNF is called "fatigued" (centres: target MNF 98% → 88% of start, target RMS 92% → 121%).
5. **Score and alarm:** fatigue score = d_fresh / (d_fresh + d_fatigued), 0 = at the fresh centre, 1 = at the fatigued centre (`lib/kmeans_score.m`), averaged over 15 s. The alarm fires the first time the score reaches 0.5, the border between the states, and stays on.

**Test:** 78 folds; each leaves out one person and one movement type, so the states are found without the test person and without the test exercise (`classify_unsupervised_warning.m`). The trial end is used only to score the result.

## What is in this folder

| Folder / file | Contents |
|---|---|
| `app/` | The app: `EMGFatigueMonitorApp.mlapp` (App Designer), its logic (`fm_*.m`) and the model (`exhaustion_model.mat`: the two state centres fitted on all 13 people, plus the 78 held-out models of the test for honest demos) |
| `lib/` | Shared functions: loading, filtering, features, model inputs, k-means states and score. `fatigue_params.m` holds every setting |
| `build_features.m` | Builds the feature table from the full raw dataset |
| `classify_unsupervised_warning.m` | **Main analysis:** the new-person, new-exercise test |
| `save_exhaustion_model.m` | Saves the app model (after the main analysis) |
| `analysis_fatigue_phases.m` | Makes Fig01 in `results/figures/` (see "Figures" below) |
| `classify_freq_only_warning.m` | Check: the same test with the 4 frequency inputs only (MNF, MDF), compared with the final 8-input model (needs `results/final_warning.mat`) |
| `check_near_end_definitions.m` | Check: the result under four definitions of "near the end" (last 60 s, last 120 s, last 20% of each trial, no cut-off), from the saved scores in `results/final_warning.mat` |
| `features/` | Ready-made feature table of all 145 trials, so the analyses run without the raw data |
| `data/cerqueira/` | **Raw data of 3 demo trials only** (see below) |
| `results/` | Printouts of the main analysis, the two checks and the app tests; `figures/` holds the figures made by the MATLAB code in this folder |
| `report/` | The final report (`Final Project Report_Group 1_Medical Computer.pdf` and `.docx`) |
| `report_figures/` | The 11 figures of the final report, in report order (see "Figures" below) |
| `slides/` | The final presentation |

## Demo data

The full raw dataset is about 13 GB, so only the trials used in the demo are included, each with its subject's MVC recordings and the trial's label file:

| Trial | Movement | Length | What the app shows |
|---|---|---|---|
| **S1 T6** | biceps curl, left arm | 211 s | **main demo:** alarm at 109 s, 102 s before exhaustion |
| S7 T8 | shoulder abduction, left arm | 171 s | honest miss: the score peaks at 0.42, no alarm |
| S11 T12 | compound reach (posterior deltoid), left arm | 207 s | backup: alarm at 89 s, 118 s before the end |

Any other subject/trial in the app needs the full dataset. To add it, download the Cerqueira 2024 dataset (Zenodo, doi:10.5281/zenodo.14182446) into `data/cerqueira/` with the same layout: `emg/sEMG_data/subject_N/trial_M.csv`, `emg/sEMG_data/subject_N/MVC/`, `labels/self_perceived_fatigue_index/subject_N/`. The label files are only read for display; the model does not use them.

If you choose a subject/trial whose data is not in `data/cerqueira/`, the app does not crash. A popup ("Trial data not available") says which files are missing, lists the trials that are available, and points to the dataset download. The status bar turns yellow ("No data for Subject X, Trial Y - choose another trial"), the plots are cleared, and Play does nothing until a trial with data is loaded. The list of available trials is read from the folder, so it updates when you add more data. The check is in `app/fm_load_trial.m`.

## How to run

Needs MATLAB R2025b or later with the Signal Processing Toolbox. The app runs without the Statistics and Machine Learning Toolbox; the analysis scripts (which fit k-means) still need it. Open MATLAB in this folder, or run `matlab -batch "name"` from a terminal in this folder.

**1. App demo (works with this folder as it is)**
1. Open `app/EMGFatigueMonitorApp.mlapp` in App Designer and press Run (or type `cd app` then `EMGFatigueMonitorApp`).
2. Choose subject 1, trial 6, model "held-out", speed x5. Press **Load**, then **Play**.
3. For 20 s the app measures the personal baseline. Then the fatigue score rises; the bar turns red at 109 s (fatigued state); the recording ends at 211 s with "alarm came 102 s before the end".

"held-out" uses the states found without this person and without this movement type, exactly as in the test. "full" uses the states found on all 13 people, for new recordings.

**2. Reproduce the main result (works with this folder as it is)**

| # | Command | Output |
|---|---|---|
| 1 | `classify_unsupervised_warning` | `results/final_warning.txt`: per-person AUC 0.727; `results/final_warning.mat`; Fig06 |
| 2 | `save_exhaustion_model` (after step 1) | `app/exhaustion_model.mat`, `results/exhaustion_model_check.txt` (the two centres) |
| 3 | `classify_freq_only_warning` (after step 1) | `results/freq_only_warning.txt`: frequency inputs only, AUC 0.687 vs 0.727; Fig07 |
| 4 | `check_near_end_definitions` (after step 1) | `results/near_end_definitions.txt`: EMG and elapsed time under four definitions of "near the end" |

**3. Figures:** see "Figures" below.

**4. With the full dataset only**
- `build_features` rebuilds `features/features_all.mat` from all raw trials (takes long).

## Figures

Fig01, Fig06 and Fig07 are made by the MATLAB code in this folder (`matlab -batch "name"`). Figures in `results/figures/`:

| Figure | Shows | Made by |
|---|---|---|
| Fig01 | MNF of the target muscle through the trials: fatigue is visible | `analysis_fatigue_phases` (also writes `results/step2b_stats.txt`) |
| Fig02–Fig04 | The app on S1 T6: baseline, just before the alarm, end | screenshots of the app (the script that made them was removed) |
| Fig05 | The App Designer app at the end of S1 T6 | screenshot of the app (the script that made it was removed) |
| Fig06 | Main result: per-person AUC (EMG states vs elapsed time), AUC per held-out exercise, alarm lead times | `classify_unsupervised_warning` |
| Fig07 | Frequency inputs only vs the final model: per-person AUC, AUC per held-out exercise, alarm lead times | `classify_freq_only_warning` |

The figures explaining each method step and the main result were drawn separately (in Python) for the presentation and the report, from the feature table and `results/final_warning.mat`; nothing was refitted. The report's 11 figures are in `report_figures/`, numbered as in the report. Figure05 is Fig01 and Figure11 is Fig04; the other nine are not remade by the code in this folder.
