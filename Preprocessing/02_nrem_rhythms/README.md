# NREM extraction, rhythm detection and coupling

## 01  Match EEG, staging and rejection indices

Open MATLAB in this folder. Initialise EEGLAB and FieldTrip before running. For example, add the folders containing `eeglab.m` and `ft_defaults.m`, then run `eeglab nogui` and `ft_defaults`. Place files for each subject under the same night and source cohort. Example for first_night and cibr:

```text
inputs/first_night/cibr/sub-013.set
inputs/first_night/cibr/sub-013.fdt
inputs/first_night/cibr_stage_new/sub-013.mat
inputs/first_night/cibr_dele/sub-013_dele.mat
```

Use the EEG exported by module 01 and its companion FDT when stored externally. Supply the original whole-night staging MAT with `data2` or `stage_result`, and the QC MAT with `artout.allNREM` and `artout.delepoch` in original 1-based 30-s epochs. For the second night the rejection folder is `cibr_dele_file`. Substitute `szu` consistently for that cohort. Use numeric source IDs. A supported `_00` version takes precedence. Include only night/cohort combinations you have prepared.

```matlab
cfg = struct;
cfg.input_root = 'inputs';
cfg.output_root = 'outputs';
cfg.nights = {'first_night'};
cfg.cohorts = {'cibr'};
cfg.subjects = {'013'};
cfg.skip_existing = false;
report = batch_extract_clean_nrem(cfg);
assert(~isempty(report) && all(strcmp({report.status},'completed')), 'Inspect the batch report before continuing.');
```

## 02  Detect events on retained epochs

```matlab
for k = 1:numel(report)
    r = report(k);
    run_nrem_rhythms(r.output_set,r.output_stage, ...
        fullfile('outputs','events',r.night,r.cohort),'C3');
end
```

The runner calls the SO, spindle/theta and coupling functions in dependency order. Use the matched staging in `outputs/<night>/<cohort>/staging/` with the SET/FDT in the sibling `eeg/` folder. Filtering and amplitude windows respect retained contiguous runs. The original study scripts used a smoothed Hilbert envelope for candidate detection. This release uses the 200-ms moving RMS described in Methods and uses the Hilbert envelope to locate the amplitude peak for coupling. This change can affect event counts and coupling estimates. The optional marker and SO-trough epoch utilities (`step05`, `step06`) operate on event outputs.
