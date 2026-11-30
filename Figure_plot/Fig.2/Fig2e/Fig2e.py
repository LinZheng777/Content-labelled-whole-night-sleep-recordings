"""Reproduce Fig. 2e: first-night TST Bland-Altman panels.
Run: python Fig2e.py
Inputs are beside this script. Figures are saved to the sibling Fig2e_output directory.
Each panel uses its own complete pairs; no log transformation is applied.
Dashed lines are mean difference +/- 1.96 sample SD, not confidence intervals.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT.parent / 'Fig2e_output'
OUTPUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 10, 'svg.fonttype': 'none',
                     'axes.spines.top': False, 'axes.spines.right': False})
PANELS = [
    ('left', 'TST: Self-report vs EEG', 'Mean of Self-report and EEG (min)', 'Self-report - EEG (min)'),
    ('middle', 'TST: Self-report vs Actigraphy', 'Mean of Self-report and Actigraphy (min)', 'Self-report - Actigraphy (min)'),
    ('right', 'TST: EEG vs Actigraphy', 'Mean of EEG and Actigraphy (min)', 'EEG - Actigraphy (min)'),
]
fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), layout='constrained')
results = []
for ax, (tag, title, xlabel, ylabel) in zip(axes, PANELS):
    data = pd.read_csv(ROOT / f'Fig2e_{tag}_paired_data.csv')
    x = data['pair_mean_min'].to_numpy(dtype=float)
    y = data['difference_min'].to_numpy(dtype=float)
    if not (np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError(f'{tag}: input contains non-finite pairs')
    bias, sd = y.mean(), y.std(ddof=1)
    lo, hi = bias - 1.96 * sd, bias + 1.96 * sd
    ax.scatter(x, y, s=16, color='#493F3D', alpha=0.85, linewidths=0)
    ax.axhline(bias, color='#494949', linewidth=1.5, label='Mean difference')
    ax.axhline(lo, color='#777777', linestyle='--', linewidth=1, label='LoA')
    ax.axhline(hi, color='#777777', linestyle='--', linewidth=1)
    ax.text(0.02, bias, f'Mean = {bias:+.1f} min', transform=ax.get_yaxis_transform(),
            va='bottom', fontsize=9)
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    ax.tick_params(direction='out')
    if tag == 'left':
        handles, labels = ax.get_legend_handles_labels()
        ax.legend(handles[::-1], labels[::-1], loc='upper left', frameon=False, fontsize=8)
    results.append({'panel': tag, 'n': len(y), 'bias_min': bias,
                    'LoA_lower_min': lo, 'LoA_upper_min': hi})
for ext in ('svg', 'png'):
    fig.savefig(OUTPUT / f'Fig2e_first_night.{ext}', dpi=300, bbox_inches='tight')
plt.close(fig)
print(pd.DataFrame(results).to_string(index=False))

