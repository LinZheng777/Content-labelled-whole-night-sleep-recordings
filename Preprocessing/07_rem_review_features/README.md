# REM EEG preprocessing and spectral features

Two scripts are used in sequence.

## 1. REM extraction and manual QC — `step01_review_rem.py`

Extracts 30-s REM epochs and opens the visual QC interface. QC uses 0.1–40 Hz filtering and M1/M2 average reference. After all epochs are marked Good or Bad, `finalize` reopens the original EEG, applies a separate 0.5–45 Hz filter with the same reference, and exports only Good epochs.

## 2. Spectral feature extraction — `step02_extract_rem_features.py`

Reads the PSD-ready output from Script 1 and calculates Welch PSD (2-s Hamming window, 50% overlap), then extracts FAA, Fz relative theta, Oz relative alpha, and the theta/alpha ratio. FAA can be calculated in sensor space (default) or CSD space.

## Run

Install dependencies:

```bash
pip install mne numpy pandas scipy matplotlib
```

Extract REM epochs and open QC:

```powershell
python step01_review_rem.py extract --eeg "D:\EEG\sub-001.vhdr" --staging "D:\EEG\sub-001.tsv" --column Stage --subject sub-001 --night night1 --output "D:\REM_QC\sub-001"
```

Resume QC if needed:

```powershell
python step01_review_rem.py review "D:\REM_QC\sub-001"
```

After every REM epoch is marked Good or Bad, generate the 0.5–45 Hz PSD-ready data:

```powershell
python step01_review_rem.py finalize --eeg "D:\EEG\sub-001.vhdr" --staging "D:\EEG\sub-001.tsv" --column Stage --qc-folder "D:\REM_QC\sub-001" --output "D:\REM_PSD_ready\sub-001"
```

Extract spectral features:

```powershell
python step02_extract_rem_features.py "D:\REM_PSD_ready\sub-001" --faa-space sensor
```

Use `--faa-space csd` for the CSD-based FAA variant. The feature script writes `rem_features_sensor.csv` or `rem_features_csd.csv` into the PSD-ready folder.

## Input and outputs

Supported continuous EEG formats: FIF, BrainVision VHDR, EDF, and EEGLAB SET. For split recordings, list all parts after `--eeg` in chronological order; parts must be contiguous and have matching channels and sampling frequency. The staging file must contain one 30-s stage per row (REM coded as `4` or `REM`; default column: `Stage`).

The QC folder contains the 0.1–40 Hz review data and `rem_qc.csv`. The PSD-ready folder contains `clean_rem_0.5-45Hz.npy`, channel information, the original epoch manifest, processing metadata, and the feature CSV.

**Important:** Use the 0.1–40 Hz data only for visual QC. Spectral features are calculated from the independently filtered 0.5–45 Hz data generated from the original EEG.
