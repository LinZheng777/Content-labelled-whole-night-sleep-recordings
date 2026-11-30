# N2/N3 EEG artifact screening and interpolation



This MATLAB workflow filters continuous EEG, supports interactive artifact
screening in N2/N3 sleep, interpolates eligible channels and saves quality-control
indices for subsequent analysis. Configure inputs in `preprocessing_config.m`
and run `preprocessing_NREM_github`. A synthetic example is included in
`example_data`; no participant data are included.

## Requirements and toolbox layout

- MATLAB (syntax checked with R2023b), Signal Processing Toolbox.
- EEGLAB 2023.1, including FIRfilt and the functions used by `pop_interp`.
- The study-adapted 64-channel Hd-SleepCleaner. Supply the toolbox folders as described in [toolbox setup](THIRD_PARTY.md) before running the example or your own recording.

## Run

For a ready-to-run example, open the preprocessing folder in MATLAB and run
`run_demo_NREM`. Default configurations already point to
the supplied synthetic files. See `../README.md` for the project layout.

For your own recording:

1. Add this source folder to MATLAB's path.
2. Edit `preprocessing_config.m`: specify the input EEG/staging files, staging
   variable, subject ID, original montage order and a fresh output directory.
3. Run:

```matlab
cfg = preprocessing_config();
outputs = preprocessing_NREM_github(cfg);
```

Input EEG is a MAT file containing one continuous EEGLAB structure named
`EEG`. The 64 data rows must follow the labels in the configuration; relabeling
another montage is not sufficient. The supplied toolkit contains fixed study
channel indices. Staging is a named numeric vector with one label per original
30-second epoch. Specify either negative coding (W=1, REM=0, N1=-1, N2=-2,
N3=-3) or positive coding (W=0, N1=1, N2=2, N3=3, REM=4). No automatic guessing
between staging variables or coding schemes occurs.

## Processing performed

1. Apply a Kaiser FIR low-pass filter (passband edge 30 Hz, stopband edge
   49.75 Hz, ripple 0.02 dB, stop attenuation 60 dB) when enabled.
2. Resample to 125 Hz if needed, then apply **one** Kaiser FIR high-pass filter:
   passband edge **0.1 Hz**, stopband edge **0.08 Hz**, ripple 0.05 dB,
   stop attenuation 30 dB. Both filter design and application are explicit.
   The 0.1-Hz value is a passband edge, not a claimed -3-dB cutoff.
   Supply inputs without prior high-pass filtering.
3. Review N2/N3 artifacts using four markers on the original working reference
   and four on an artifact-aware average reference. Marker bands are
   0.5-4.5 Hz and 20-30 Hz. First-pass GUI threshold settings are 8/10/8;
   second-pass settings are 10/12/10. Actual decisions remain manual.
4. Save a review checkpoint, then run the supplied epoch-wise spherical
   interpolation routine with an explicit 30-s duration and 125-Hz rate.
   The adapted cleaner rejects an epoch when at least three pairs of bad channels are close neighbours according to its montage adjacency matrix.
5. Save continuous EEG and original-epoch quality indices. No time samples
   are removed. A label for a final incomplete epoch is excluded from QC;
   larger staging mismatches stop execution.

The input reference is retained for the first screening pass.
Artifact-aware average-referenced EEG is used for the second pass
and retained for interpolation/export. No additional mastoid rereferencing is
introduced. This routine is designed for N2/N3; it does not establish REM QC.

## Outputs

- `sub-XXX_review.mat`: EEG immediately before interpolation (`EEG_review`),
  binary channel-by-epoch `artndxn`, internal `visnum`, original staging and
  checkpoint configuration. Contains participant EEG; do not commit it.
- `sub-XXX.mat`: interpolated continuous `EEG0`.
- `sub-XXX.set` plus `.fdt`: the same continuous signal in EEGLAB format.
- `sub-XXX_dele.mat`: `artout`, original-epoch artifact matrix and staging.
- `sub-XXX_provenance.mat`: configuration, MATLAB version and processing flags.

Important `artout` fields:

| Field | Meaning |
| --- | --- |
| `allNREM` | Original 1-based epochs labeled N2 or N3 |
| `cleanNREM` | Retained N2/N3 epochs, including accepted interpolated epochs |
| `delepoch` | Rejected N2/N3 epochs; exclude them during later NREM extraction |
| `retained_interpolated` | Retained epochs classified as interpolated by the toolkit |
| `freeN2N3` | Retained epochs outside the interpolated category |
| `cleanrate` | Fractions without interpolation, with interpolation, rejected |
| `chansBAD` | Toolkit indices in its reduced montage; not original EEG rows |
| `chansBAD_original` | Corresponding original 64-channel row indices |

Rejected epochs are **marked, not deleted**. Do not assume they were successfully
interpolated. Accepted interpolated epochs need not have C3 interpolated:
the epoch classification can reflect any channel processed by the toolkit.
Excluded physiological channels are not equivalent to bad EEG channels.
Further NREM extraction must remove rejected epochs from EEG and analysis
staging together and account for boundaries between retained time intervals.

## Repeat interpolation and export

Set `cfg.review_checkpoint` to a checkpoint generated by this function and
choose a new output directory. This bypasses filtering and manual screening,
and repeats interpolation/export on the saved EEG. The checkpoint contains
both the artifact matrix and the EEG in its reviewed reference/filter state.

Channels are not zeroed by default. Set `cfg.zero_globally_bad_channels=true`
to zero globally bad channels using their original EEG row indices; this
applies to both MAT and SET exports. The toolkit's `interpNREM` field describes
epoch classification rather than a channel-by-epoch log of numerical changes.

## Verification scope

Manual GUI
decisions and full-night interpolation must be verified on the user's data;
no new participant processing or scientific result is claimed by this release.
