# ECG and stage-specific heart-rate variability

The study used the HRnV-Calc graphical interface for conventional HRV. The folder contains the official HRnV-Calc v1.0.0 release and the PhysioNet Cardiovascular Signal Toolbox (PCST) v1.0.0 dependency specified by its installer. These are the distributed versions in this repository. The version used during original data collection and analysis has not been independently verified.

## Open the GUI

1. Open the `HRnV-Calc` subfolder as the current folder in MATLAB. The upstream requirements are MATLAB R2017b or later with Signal Processing, Wavelet, Statistics and Machine Learning, Deep Learning and Image Processing toolboxes.
2. Run `HRnV_Calc` to open the Data Loader. The PCST folder is included. The upstream demo ECG file is `Demo/Demo_Data/Demo_ECG/Demo_NSR16786.txt` (128 Hz).
3. For study ECG, select 125 Hz after preprocessing. The released GUI initially selects 250 Hz. Review R peaks in the QRS viewer and select conventional HRV in the settings. Keep participant, night and stage identifiers with each export.

## Study settings

The manuscript reports simultaneous bilateral wrist ECG at 500 Hz with online filtering at 0.3–70 Hz. The two channels were averaged, resampled to 125 Hz and filtered with a bidirectional second-order 40-Hz low-pass IIR filter. These steps describe preparation of the study signal before HRnV-Calc. The manuscript specifies a window-based peak-energy detector and separate N2 and N3 estimates.

Reported measures are mean RR, SDRR, heart rate, SDHR, RMSSD, pNN50, relative VLF (0.0033–0.04 Hz), LF (0.04–0.15 Hz) and HF (0.15–0.4 Hz) power, and LF/HF. The upstream demo uses its own settings.

## Software and attribution

- [Official HRnV-Calc v1.0.0 release](https://github.com/nliulab/HRnV-Calc/releases/tag/v1.0.0). The release archive SHA-256 is `5373fd67f39eda9151c9172a62f8507bce8fb6d458df51feb3d0d8c0e741c54f`.
- [PCST v1.0.0 on PhysioNet](https://physionet.org/content/pcst/1.0.0/). The downloaded archive SHA-256 is `7e5ac4ca77f0dec88b1dfecbadfe9e460aaf0fe441462dedce72886540c73e93`.
- Cite [Niu et al. (2023)](https://doi.org/10.21105/joss.05391) and [Vest et al. (2018)](https://doi.org/10.1088/1361-6579/aae021). The upstream licences and attribution accompany the source.

Local portability edits set the GUI folder picker to the current directory and remove workstation paths in optional PCST examples. The archive checksums identify the downloaded originals.
