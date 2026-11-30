# Whole-night multimodal sleep analysis

This repository contains the processing workflows and plotting code for the cued and undisturbed nights of the sleep study. The two directories have different starting points.

| Starting point | Instructions |
| --- | --- |
| Regenerate a manuscript plot from its supplied processed data | [Main Figures 2–7](Figure_plot/README.md). Choose the panel and run its Python or MATLAB entry point. |
| Process EEG, sleep staging, wrist actigraphy or ECG, or fit a sleep-quality CCA model | [Nine preprocessing and analysis modules](Preprocessing/README.md). Each module describes its input layout, dependencies, execution order and outputs. |

## Run a first figure

From this directory, with Python, NumPy, pandas, SciPy and Matplotlib installed:

```text
cd Figure_plot/Fig.2/Fig2d
python Fig2d.py
```

The script reads the accompanying CSV and writes the TST scatter plots and correlation table. For MATLAB panels, set the current folder to the relevant figure directory before running the script. Additional requirements for individual panels are listed in the figure guide.

## Analysis inputs

Keep the directory structure intact. In particular, the CCA workflow reads the paired feature tables in `Figure_plot/Fig.5/`. When processing new recordings, keep participant, night and cohort together. The EEG QC and NREM workflows require external MATLAB toolboxes, including the study-adapted Hd-SleepCleaner for module 01. See [toolbox setup](Preprocessing/01_manual_eeg_qc/THIRD_PARTY.md).
