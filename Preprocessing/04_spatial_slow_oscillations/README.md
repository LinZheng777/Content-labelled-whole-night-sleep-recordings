# Spatial slow oscillations

Use a matched SET/FDT and staging MAT from module 02. Keep each source cohort separate when its numeric subject IDs can overlap those of another cohort.

**MATLAB participation and delays.** With EEGLAB and FieldTrip initialised, run the following in this folder. The two paths refer to the same subject and night. The runner calls detection and local/global classification before estimating origins and delays.

```matlab
run_spatial_so('inputs/eeg/sub-013_NREM.set', ...
    'inputs/staging/sub-013_NREM_staging.mat','outputs/spatial')
```

**Python distances and networks.** Use Python with NumPy, SciPy, pandas, MNE, matplotlib and h5py. Prepare `inputs/<night>/eeg/` with matched `sub-XXX_NREM.set` and companion FDT files at 125 Hz. Place the corresponding `sub-XXX_NREM_staging.mat` containing the retained `data2` vector (-2 = N2, -3 = N3) in `inputs/<night>/staging/`. Open this folder and run:

```text
python step01_analyse_so_propagation.py run --night night1 --eeg-dir inputs/night1/eeg --staging-dir inputs/night1/staging --out results
python step01_analyse_so_propagation.py run --night night2 --eeg-dir inputs/night2/eeg --staging-dir inputs/night2/staging --out results
python step02_plot_so_networks.py --results results --out figures --exclude sub-009
```

Step 02 reads the participant JSON/NPZ pairs under `results/night1/` and `results/night2/`. The study command explicitly excludes sub-009. The group plots for the main spatial analysis use the undisturbed night. Use a fresh results folder after changing inputs. The separate `analyse_slow_wave_involvement_and_travel.py` includes an alternative detector and shared plotting utilities. The relative-threshold study workflow starts with the numbered script above.

For the undisturbed night alone, supply only the night2 inputs and add `--night night2` to step 02.
