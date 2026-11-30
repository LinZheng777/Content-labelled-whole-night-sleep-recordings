# Sleep-quality canonical correlation analysis

Run from this directory with NumPy, SciPy, pandas, scikit-learn and statsmodels.

```text
python sleep_quality_cca.py first N2 results/first_N2
python sleep_quality_cca.py first N3 results/first_N3
python sleep_quality_cca.py second N2 results/second_N2
python sleep_quality_cca.py second N3 results/second_N3
```

The four fits are independent. By default the script reads `../../Figure_plot/Fig.5/Fig5_<night>_<stage>_objective.csv` and the corresponding `_subjective.csv`. Both files must have unique matching `subjects` identifiers, `age`, `gender` and numeric feature columns. The subjective table includes `GeneralSleepQuality` for canonical-score orientation. These input tables already contain the selected features. For your own pair use `--input-dir inputs` with the same filenames. Set `--raw-phase-radians` only for untransformed phase columns with the expected prefixes.

Each side is standardised and reduced to five PCs before fitting five CCA modes. The script exports participant scores, Spearman correlations of original features with U1/V1 and 10,000-permutation mode tests. Modes are corrected together with Benjamini-Hochberg within each night/stage model. In `modes.csv`, `permutation_p` is the empirical p and `fdr_bh_within_five_modes` the adjusted value.

Figure 5 reports the mode-wise permutation p. The BH column is an additional analysis. First-mode correlations are 0.6313 and 0.6657 on the cued night and 0.4721 and 0.4518 on the undisturbed night (N2 and N3, respectively). See the [figure guide](../../Figure_plot/README.md).
