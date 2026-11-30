# Manual REM review and spectral features

Install Python, Tk, mne, numpy, pandas, scipy and matplotlib. Run the commands in this directory. Use a separate output folder for each participant and night. Input EEG and staging must start at the same instant, with one 30-second stage per row. The default CSV column is Stage and REM is 4. Use --column to select another header.

    python step01_review_rem.py extract --eeg recording.vhdr --staging stages.csv --subject sub-013 --night rest --output output/sub-013_rest
    python step01_review_rem.py review output/sub-013_rest
    python step02_extract_rem_features.py output/sub-013_rest

The first command extracts all complete REM epochs and opens the GUI. Use --extract-only to defer review. Whole-night FIF, BrainVision, EDF and continuous EEGLAB SET inputs are supported. For a split recording list all parts after --eeg in chronological order. Parts must be contiguous with no missing recording time. Supply the signals at the desired preprocessing/reference stage. Extraction preserves their values; ICA, filtering and rereferencing are separate upstream steps.

Each frame shows one original 30-second REM interval. The reviewer visually inspects the traces for residual artefacts and assigns one good/bad label to the entire epoch. Adjacent-channel counts play no role in this decision. ECG and EMG are excluded. Use Next channels to inspect all remaining channels and Zoom to adjust the vertical scale. Good / keep and Bad / reject save the decision immediately and advance. Previous allows corrections. Close and resume at any time. The original epoch indices, onset in seconds, duration, participant, night, stage and decisions are in rem_qc.csv. Unreviewed epochs are pending. Keep rem.npy, rem-info.fif and the CSV together in their original row order.

Features require completed review and at least one good epoch. For each retained epoch the script computes Welch PSD with 2-second Hamming windows and 50% overlap. It averages PSDs across good epochs, then integrates by summing frequency bins times the bin width (inclusive band edges). This keeps Welch windows within the original 30-second intervals. The output CSV contains one row for that participant and night.

- FAA: natural log absolute 8–13 Hz power at F4 minus natural log absolute 8–13 Hz power at F3.
- Mid-frontal relative theta (%): 100 times Fz power at 4–8 Hz divided by Fz power at 0.5–45 Hz.
- Theta/alpha ratio: Fz relative theta divided by Oz relative alpha (8–13 Hz divided by 0.5–45 Hz at Oz).

The default sensor mode uses the input EEG reference. For the CSD-based FAA variant found in the historical spectral script, append --faa-space csd; this uses scalp EEG with standard 10–20 positions for FAA only. Keep the same input reference, channel set, cleaning and FAA mode across participants and nights. The filenames distinguish the two modes.
