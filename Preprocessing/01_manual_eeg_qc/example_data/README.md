# Synthetic EEG example

These files contain deterministic simulated signals, not participant data.
They can be shared with this code for demonstration and software checks.

- `sub-demo_eeg.mat`: a continuous EEGLAB structure named `EEG`, with 64
  channels in the configured study order, 250-Hz sampling and 480-s duration.
  No high-pass, low-pass or rereferencing has been applied by the generator.
- `sub-demo_staging.mat`: 16 aligned 30-s labels. `data2` uses W=1, REM=0,
  N1=-1, N2=-2, N3=-3. `stage_result` uses W=0, N1=1, N2=2, N3=3, REM=4.
- `example_info.mat`: generator seed, sizes and deliberately modified epochs.

There are nine N2/N3 epochs and four REM epochs. Original epoch 4 contains
added high-frequency activity at C3; original epoch 12 contains an added
transient in Fp1/Fp2/C3. These artifacts illustrate manual inspection rather
than defining required rejection decisions or measuring algorithm accuracy.
There is no expected scientific outcome from these simulated recordings.

Run `generate_example_data` from the 01_manual_eeg_qc folder to recreate the files after
moving existing example files aside. The fixed random seed is 20261026.

Run `run_demo_NREM` in MATLAB from `01_manual_eeg_qc`. See module 07 for REM review.
