# Figure 2

These scripts regenerate the available Figure 2 panels from the processed data included in each panel folder. The scripts locate their inputs relative to their own files.

Install the Python dependencies:

    python -m pip install numpy pandas matplotlib scipy scikit-learn

From the Figure 2 directory, run:

| Command | Output |
| --- | --- |
| `python Fig2a/Fig2a.py` | Sleep-stage composition for the cued night (149 participants), saved in `Fig2a_output/`. The right panel excludes Wake and N1 from each participant's denominator. |
| `python Fig2c/Fig2c.py` | Mean ROC curve from the supplied labels and predictions, saved in `Fig2c/`. |
| `python Fig2c/Fig2c_premutation.py` | AUC permutation inset from the supplied summary CSV, saved in `Fig2c/`. |
| `python Fig2d/Fig2d.py` | TST correlations and plots, saved in `Fig2d/`. Spearman correlations use raw minutes, plot axes use natural logs, and BH correction covers the three TST comparisons. |
| `python Fig2e/Fig2e.py` | Cued-night TST Bland–Altman panels, saved in `Fig2e_output/`. |

