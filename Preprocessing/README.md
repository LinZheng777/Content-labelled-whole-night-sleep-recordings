# Sleep preprocessing and analysis

Open the module directory before executing its commands. The nine modules cover different analyses. The dependencies are 01 → 02 → 04 for spatial EEG, and manual REM review → REM features within 07. Other modules have their own inputs. The two stage encodings used by the study are specified below. Keep night, acquisition cohort and source subject together when matching files.

| Directory | Entry point | Inputs and output |
| --- | --- | --- |
| 01_manual_eeg_qc | MATLAB: `run_demo_NREM` or `outputs = preprocessing_NREM_github(cfg)` | Edit `cfg = preprocessing_config()`. Review the eight N2/N3 marker screens, then export the reviewed EEG and `artout`. The example is synthetic. Eligible channels are interpolated; rejected original 30-s epochs are listed in `artout.delepoch`. |
| 02_nrem_rhythms | MATLAB: `batch_extract_clean_nrem(cfg)`, then `run_nrem_rhythms` | Match SET, staging MAT and artifact MAT by subject and night. Remove rejected epochs from EEG and staging together. Analyse C3 slow oscillations, fast/slow spindles, theta events and stage-specific coupling. |
| 03_sleep_architecture | `python sleep_statistics.py staging.csv results.csv` | One complete whole-night recording in chronological order, one 30-s stage per row. Use `--column sleep_stage` for a headered file. |
| 04_spatial_slow_oscillations | MATLAB: `run_spatial_so(set_file, staging_mat, output_dir)`; Python: `step01_analyse_so_propagation.py run --help` | Per-channel SO detection, local/global participation and propagation. The Python workflow additionally computes distances and directed network counts. |
| 05_spindle_point_process | MATLAB: `run_spindle_model(input_dir, output_dir, 'short')` | Participant MAT files with EEG, Fs, stage_val and stage_time. Use a separate output directory for `'long'`. The Chen et al. toolbox, attribution, licence and example are included. |
| 06_sleep_quality_cca | `python sleep_quality_cca.py first N2 results/first_N2` | Reads the prepared Figure 5 objective and subjective CSV files by relative path. Use first/second and N2/N3 for the four models. |
| 07_rem_review_features | Python: `step01_review_rem.py extract`, then `step02_extract_rem_features.py` | [REM GUI and spectral feature instructions](07_rem_review_features/README.md). |
| 08_wrist_actigraphy | Python: `step01_prepare_watch_epochs.py` → `step02_train_sleep_wake.py` → `step03_summarise_watch_sleep.py` | [Wrist jerk and sleep estimates](08_wrist_actigraphy/README.md). |
| 09_ecg_hrv | MATLAB: `HRnV_Calc` | [ECG and stage-specific HRV using the GUI](09_ecg_hrv/README.md). |

## Module instructions and input layouts

[01 EEG QC](01_manual_eeg_qc/README_NREM.md) · [02 NREM rhythms](02_nrem_rhythms/README.md) · [03 sleep architecture](03_sleep_architecture/README.md) · [04 spatial SO](04_spatial_slow_oscillations/README.md) · [05 spindle timing](05_spindle_point_process/README.md) · [06 CCA](06_sleep_quality_cca/README.md) · [07 REM](07_rem_review_features/README.md) · [08 actigraphy](08_wrist_actigraphy/README.md) · [09 ECG](09_ecg_hrv/README.md).

For MATLAB modules 01, 02 and 04, `../toolboxes/` relative to the module may hold `eeglab2023.1/`, `Hd-SleepCleaner-master/` and `fieldtrip-20240214/`. These folders must contain the software itself, including the adapted cleaner functions. For 02 and 04, add EEGLAB and FieldTrip to the MATLAB path and initialise each toolbox. These external dependencies are absent from this distribution. Module 06 reads the paired tables in Figure_plot/Fig.5.

## NREM extraction and event analysis

Start EEGLAB and initialise FieldTrip with `ft_defaults`. Add the numbered NREM folder to the MATLAB path. The EEG and staging supplied to extraction must cover the same original recording. Each artifact file must contain original 1-based epoch indices. Matching occurs within each night and cohort. A recognised `_00` file takes priority over the unsuffixed file. Ambiguous or missing matches are reported in the batch report.

```matlab
input_root = fullfile('inputs');
output_root = fullfile('outputs');
cfg.input_root = input_root;
cfg.output_root = output_root;
cfg.nights = {'first_night'}; % Add second_night when prepared.
cfg.cohorts = {'cibr'}; % Add szu when prepared.
cfg.subjects = {};  % e.g. {'013'} for one source subject
cfg.skip_existing = true;
report = batch_extract_clean_nrem(cfg);
for k = find(ismember({report.status},{'completed','skipped'}))
    r = report(k);
    destination = fullfile(output_root,'events',r.night,r.cohort);
    run_nrem_rhythms(r.output_set,r.output_stage,destination,'C3');
end
```

Set `cfg.dry_run = true` to validate the source triplets without writing EEG. The batch layout under each night contains cohort, cohort_stage_new and cohort_dele (first night) or cohort_dele_file (second night). For individual files use `step01_get_NREM_sleep(set_file, stage_file, output_dir, dele_file)`. The matching staging output records original epoch numbers and original/concatenated sample ranges. Canonical rhythm filtering, analytic phase and spindle smoothing are calculated within continuous retained runs; event thresholds pool retained data. Detector staging is loaded from this matched output. Stage-specific event densities use the retained duration of that stage.

## Whole-night architecture

Use 0=W, 1=N1, 2=N2, 3=N3, 4=REM. YASA supplies TST, WASO, efficiencies, stage durations and sleep onset latency. Stage latencies are measured from the start of the supplied hypnogram in minutes. SE and SME are percentages. WWV, WN1V, WN2V, WN3V and WRV are population variances of stage durations in seconds across complete, non-overlapping 600-s windows (units s²). Transition probabilities use departures from the source stage and omit self-transitions.

NWB counts uninterrupted wake bouts lasting at least 2 minutes (four consecutive 30-second epochs) between first and final sleep, following the manuscript. NWB_5min follows the supplied historical script (at least 5 minutes). NSB starts a new sleep bout after a wake gap exceeding 2 minutes. These columns make the distinct conventions explicit. YASA documentation: https://yasa-sleep.org/generated/yasa.Hypnogram.sleep_statistics.html

## Spatial and temporal models

Run each spatial cohort separately if source IDs overlap. Use a new results directory for each input version; existing per-subject results may be reused. Example:

```
python step01_analyse_so_propagation.py run --night night2 --eeg-dir eeg --staging-dir staging --out travel_results --jobs 1
python step02_plot_so_networks.py --results travel_results --out travel_figures --night night2 --exclude sub-009
```

Supply both nights for group plots that compare nights. The historical spatial detector operates on the concatenated NREM recording; its treatment of joins differs from the boundary-aware canonical SO/spindle detector in folder 02. The MATLAB `run_spatial_so` workflow supplies the local/global channel participation and propagation-delay summaries.

For the temporal model use the toolbox-specific staging codes: 1=N3, 2=N2, 3=N1, 4=REM, 5=wake. The batch entry retains 0.1-s time bins, 12–16 Hz spindle selection and the stage, SO phase and history specifications from the study script. Specify a different output directory for each night and history length.

## Sleep-quality CCA

The bundled CSV files contain the stage-specific selected features used for Figure 5. They enter the model at the feature-table stage. Upstream raw phase angles require the study transformations (sine for fast spindles, cosine for slow spindles and theta). The script matches participants by ID, applies the study missingness and zero-count rules, imputes missing feature values using within-age means, and standardises each variable. Each side retains five principal components. Outputs contain participant canonical scores, five mode-wise Spearman correlations with 10,000-permutation p values, and original-variable correlations with U1 and V1. The first mode is oriented towards better general sleep quality.

For external feature tables containing raw phase angles in radians, pass --raw-phase-radians. Omit this option for the supplied Figure 5 tables.

