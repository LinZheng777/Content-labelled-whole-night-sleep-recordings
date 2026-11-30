# Wrist actigraphy

## Within-participant classification, in order

Use one recording per run. Install NumPy, pandas, SciPy, scikit-learn and XGBoost. The three scripts below implement the manuscript design using the confirmed full-data refit for TST and WASO. These are reconstructed steps; historical prediction values may differ.

```text
python step01_prepare_watch_epochs.py inputs/motion.csv inputs/stages.csv epochs.csv
python step02_train_sleep_wake.py epochs.csv outputs/sub-013_night1
python step03_summarise_watch_sleep.py outputs/sub-013_night1/overnight_predictions.csv
```

01. Supply a headered 20-Hz CSV with x, y, z columns and an uninterrupted hour of pre-sleep wake immediately followed by the nocturnal recording. Supply the overnight-only staging CSV with a `stage` column (0=W, 1=N1, 2=N2, 3=N3, 4=REM). Align these beforehand. Every 600 motion samples must match one 30-s epoch. This step expects regular wear-screened input and counts rows; verify timing gaps before export.
02. The Methods specify 0–2 Hz power every half-second. This implementation uses the integrated one-sided periodogram of each non-overlapping two-sample jerk-magnitude window at 4 Hz, with a rectangular window and no detrending (DC retained). This spectral convention is explicit because the original final spectral estimator was unavailable. To use saved historical epoch features directly, supply columns `presleep` (1 for the initial 120 rows, then 0), `stage` and `feature_01` through `feature_60` in chronological order. Stratification, shuffle seed 42 and class weighting are implementation choices. Held-out probabilities and fold membership are in `held_out_predictions.csv`.
03. The final model is fitted to all labelled epochs. Only overnight predictions are exported for TST, WASO and SOL. The initial pre-sleep hour is used for training and evaluation only.

## Daily activity

For one day, run `python summarise_daily_activity.py inputs/hourly.csv`. Supply exactly 24 consecutive, valid hourly means of acceleration magnitude, columns `hour` (0–23) and `mean_magnitude`, after original wear screening. M10 and L5 use consecutive within-day windows at hourly resolution; RA is dimensionless. Handle each day separately. The old MATLAB M10_L5 implementation summed ranked hours and should not be used for the revised definition. Raw non-wear screening and the original IV estimates are outside this script.

## Movement signal

Run `python extract_wrist_jerk.py aligned_20hz.csv jerk.csv` with Python, NumPy and pandas. Supply one continuous, uniformly sampled 20-Hz recording with a header and acceleration columns x, y and z. Use `--axes X Y Z` for different column names. The input is the aligned 20-Hz intermediate used by the motion analysis. Raw 100-Hz wrist recordings require time alignment and resampling first.

The script follows the time-domain calculation in `ML_watch_before_second.py`. It takes every fifth sample, differentiates each axis at 4 Hz, computes the Euclidean magnitude and averages each pair of samples. Output onset is in seconds from recording start. Jerk is in input acceleration units per second. A trailing incomplete half-second is omitted.

## Sleep estimates from predictions

Run `python step03_summarise_watch_sleep.py participant_watch_predict_stage.csv`. The script prints one CSV record. Input is one participant's overnight prediction sequence in chronological order, without a header, with one row per 30 s (0 = wake, 1 = sleep). Exclude the pre-sleep training hour before running. Epoch zero should correspond to the start used for sleep latency.

Following `get_WASO_TST_of watch.py`, TST counts all predicted sleep epochs, WASO counts wake strictly between the first and last predicted sleep epochs, and SOL counts epochs before the first predicted sleep. Each epoch contributes 0.5 min. An all-wake record returns zero TST and undefined WASO and SOL.

## Original XGBoost training and prediction scripts

The archived scripts in [original_training_scripts](original_training_scripts/) use relative input and output directories. Use the layout below. Each script trains one model per participant.

| Script | Recording | Overnight prediction output |
| --- | --- | --- |
| [ML_watch.py](original_training_scripts/ML_watch.py) | First night, including the pre-sleep hour in the labelled input | `outputs/first_with_presleep/<source_id>_watch_predict_stage.csv` |
| [ML_watch_before_second.py](original_training_scripts/ML_watch_before_second.py) | Second night, including the pre-sleep hour in the labelled input | `outputs/second_with_presleep/<mapped_id>_watch_predict_beforestage.csv` |
| [ML_watch_second.py](original_training_scripts/ML_watch_second.py) | Second night, overnight only | `outputs/second_overnight/<mapped_id>_watch_predict_stage.csv` |

For the two scripts with pre-sleep data, the first 120 half-minute rows are excluded when writing overnight predictions. Those exported files can be passed directly to `step03_summarise_watch_sleep.py`.

All three scripts compute a single FFT of the entire jerk series, group the resulting magnitudes into rows of 60 features, and train XGBoost using one within-participant 50/50 split (random seed 42). The same fitted model predicts the overnight labels. The first-night script also retrains on shuffled labels for a permutation test. Each historical script computes ROC statistics using predicted binary classes. The matching output names identify the intended analysis products. The manuscript's five-fold evaluation and subsequent full-data refit cannot be verified from these archived implementations.


### Input layout for the historical scripts

Use `inputs/first_with_presleep/`, `inputs/second_with_presleep/` or `inputs/second_overnight/` according to the row above. Within each directory:

- `acceleration/<id>.csv` contains aligned, regularly sampled 20-Hz data with a header and four columns (sample index, X, Y, Z). Include the full hour before recording in both with-presleep variants.
- `staging/<id>_experts.txt` (first night) or `staging/<id>_expert.txt` (second night) has a header and two tab-separated fields: stage and cumulative segment end time in seconds. Supply overnight stages only. Historical code maps every non-Wake label, including Art, to sleep.
- For second-night runs, supply `table_match.xlsx` with mapped ID in column one and source ID in column two. The with-presleep variant reads sheet `all`; the overnight variant reads `new_match`. Use unique numeric IDs.
- The scripts create `outputs/<variant>/`. They depend on NumPy, pandas, SciPy, scikit-learn, matplotlib, XGBoost, joblib and an Excel reader such as openpyxl.
