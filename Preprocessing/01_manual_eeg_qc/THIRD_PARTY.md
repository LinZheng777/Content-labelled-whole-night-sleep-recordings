# Required MATLAB toolboxes

Install EEGLAB 2023.1 with FIRfilt and supply the study-adapted 64-channel Hd-SleepCleaner. These toolboxes are external to this package. Relative to this module, place them in `../toolboxes/eeglab2023.1/` and `../toolboxes/Hd-SleepCleaner-master/`. The former must contain `eeglab.m`; the latter must contain `functions/interpEPO.m` and `chanlocs/locs64.loc`. Alternatively, set EEGLAB_ROOT and HD_SLEEP_CLEANER_ROOT. The adapted cleaner uses the study channel ordering. Preserve upstream licences and attribution.
