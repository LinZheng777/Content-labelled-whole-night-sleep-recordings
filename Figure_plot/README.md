# Main figures 2–7

Panel scripts use the accompanying processed data. Run Python scripts with Python 3 from their panel directory, for example `python Fig7de.py` in `Fig.7`. In MATLAB, open the figure directory and run the script by name, for example `Fig5a`. Scripts generate new plots on execution. Some panels are assembled from several outputs.

Python packages used across the figures include NumPy, pandas, SciPy, Matplotlib, seaborn, scikit-learn, statsmodels, h5py and MNE. adjustText is optional for CCA label placement. For the circular plots in Figures 3 and 4, add CircStat to the MATLAB path. The MATLAB implementation of Figure 4f also uses EEGLAB. A Python alternative is supplied.

| Figure | Entry points and coverage |
| --- | --- |
| 2 | See [panel instructions](Fig.2/README.md) for a, c, d and e. The representative EEG and actigraphy example in b is outside this package. |
| 3 | Run Fig3a.py, Fig3b.m, Fig3c.m, Fig3d.m, fig3e.py and Fig3fg.py for panels a–g. The final script produces both f and g. |
| 4 | Run both Fig4a MATLAB scripts for the two history curves and both Fig4b MATLAB scripts for the two nights. Use Fig4c.py through Fig4j.py for c–j, using Fig4f_second.py for f. The spatial results are from the undisturbed night. |
| 5 | Fig5a.m and Fig5d.m report exploratory two-sided Spearman correlations with unadjusted p values before CCA. Fig5a.m generates the cued-night heatmap. The four Fig5_N2/N3_first/second Python scripts produce the canonical score, loading and permutation plots for b, c, e and f. Each side retains five principal components. Run `python Fig5e.py` from Fig.5 to generate the combined undisturbed-night scatter and permutation panel. Fig5d.m applies the same heatmap analysis on the undisturbed night (120 participants, 118 with ratings). |
| 6 | Run Fig6a.py, Fig6b.py and Fig6c.py for the stage comparisons, paired anxiety scores and FAA–anxiety correlations. |
| 7 | Fig7c.py generates ERP waveforms. Fig7de.py generates d and e from Fig7de.npz. Fig7f.py and Fig7h.py contain the plotted decoding data. Panels a, b and g are schematics. The ERP trough topographies in c require a separate plotting step. |

## Reproduction coverage

These entry points regenerate analytical panels from the distributed tables and arrays. The final manuscript layout incorporates manual assembly. Figure 2b, the schematics in Figure 7a/b/g and the trough topographies within Figure 7c have no corresponding plotting step in this directory.

For Figure 5e, the combined script prints and displays the unadjusted, mode-wise permutation p values. N2 gives 0.0031 and N3 gives 0.0063, equivalent to two stars at p < 0.01. The script displays the numbers; stars in the assembled figure are a presentation choice. In Figure 5c the threshold for showing arrows is an absolute correlation with V1 of at least 0.20.

For Figure 6a, the three paired tests use 111, 118 and 106 pairs (FAA, relative theta and theta/alpha). For theta/alpha the unadjusted p is 0.00112 and the BH-adjusted p is 0.00168 (0.002 to three decimal places). Figure 6c uses a separate two-test correction across sleep stages for the FAA correlations.

Scripts and supplied inputs were compared byte-for-byte with the archived figure run. Matching Python logs and MATLAB completion records were checked for Figures 2–7. This verifies the plotting stage from processed inputs. Regeneration of participant-level features from continuous recordings is a separate analysis.
