# Whole-night sleep architecture

From this folder run `python sleep_statistics.py inputs/staging.csv results.csv`. Install NumPy, pandas and YASA with the Hypnogram API. Supply a headerless numeric column in original overnight order, one row per 30 s. For a named column use `--column sleep_stage`. Codes are 0 = wake, 1 = N1, 2 = N2, 3 = N3, 4 = REM. Supply all scored epochs, including wake. Run separately for each participant and night.

The output CSV contains one row. YASA provides whole-night sleep duration, WASO and efficiencies. Stage latencies are in minutes from recording start. Stage variance measures (including WN3V) use durations in seconds across complete 10-minute windows. Transition probabilities condition on departures from the source stage. NWB uses the manuscript's minimum of 2 minutes of continuous wake between the first and last sleep epochs. The explicitly labelled NWB_5min column is provided for comparison with the original calculation.
