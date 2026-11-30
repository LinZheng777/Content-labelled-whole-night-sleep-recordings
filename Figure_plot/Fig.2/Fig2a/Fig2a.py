"""Sleep-stage percentages and NREM2/3-versus-REM composition.
Run: python Fig2a.py. Input: Fig2a.csv beside this script.
Left: original whole-recording stage percentages.
Right: per-participant N2+N3 and REM, divided by N2+N3+REM.
Wake and N1 are excluded from the right-panel denominator.
Black summary markers show mean +/- SEM across participants.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parent
output = ROOT.parent / 'Fig2a_output'
output.mkdir(exist_ok=True)


for night, label in [('first', 'Cued night')]:
    df = pd.read_csv(ROOT / 'Fig2a.csv')
    wcol = 'W/N1 percent (%)' if 'W/N1 percent (%)' in df else 'W/N1 percent (min)'
    cols = [wcol, 'N2 percent (%)', 'N3 percent (%)', 'REM percent (%)']
    a = df[cols].apply(pd.to_numeric, errors='raise')
    if not np.isfinite(a.to_numpy()).all() or (a < 0).any().any():
        raise ValueError('Missing, negative or non-finite stage percentages require review.')
    if not np.allclose(a.sum(axis=1), 100, atol=0.1):
        raise ValueError('Stage values do not sum to 100%; check input units.')
    # The historical W/N1 column has a misleading (min) suffix, but its values
    # are percentages, validated against all four stage columns above.
    nrem = a.iloc[:,1] + a.iloc[:,2]
    rem = a.iloc[:,3]
    den = nrem + rem
    if (den <= 0).any(): raise ValueError('No eligible N2/N3/REM data for one or more participants.')
    right = np.column_stack([100*nrem/den, 100*rem/den])
    assert np.allclose(right.sum(axis=1), 100)
    export = pd.DataFrame({'subjects':df.subjects, 'NREM23_percent_excluding_W_N1':right[:,0], 'REM_percent_excluding_W_N1':right[:,1]})
    export.to_csv(output / f'Fig2a_{night}_normalised_ratios.csv',index=False)
    plt.rcParams.update({'font.family':'Arial','font.size':10,'svg.fonttype':'none', 'axes.spines.top':False,'axes.spines.right':False})
    rng = np.random.default_rng(42)
    summary=[]
    def panel(ax, values, labels, colours, name):
        for j, (label, colour) in enumerate(zip(labels,colours)):
            v=np.asarray(values)[:,j];mean=v.mean();sem=v.std(ddof=1)/np.sqrt(len(v))
            ax.scatter(j+rng.uniform(-.15,.15,len(v)),v,s=9,c=colour,alpha=.7,edgecolors='none')
            ax.errorbar(j+.29,mean,yerr=sem,fmt='_',color='black',capsize=3,markersize=7,lw=1)
            summary.append([name,label,len(v),mean,sem])
        ax.set_xticks(range(len(labels)),labels);ax.set_xlim(-.5,len(labels)-.5);ax.set_ylim(0,100)
        ax.set_xlabel('Expert staging' if name=='whole_recording' else 'Ratio of NREM2/3 and REM')
    fig,axes=plt.subplots(1,2,figsize=(5.8,4),gridspec_kw={'width_ratios':[1.7,1]},layout='constrained')
    panel(axes[0],a.to_numpy(),['W/N1','N2','N3','REM'],['#cccccc','#111111','#111111','#999999'],'whole_recording')
    panel(axes[1],right,['NREM2/3','REM'],['#111111','#999999'],'excluding_W_N1')
    axes[0].set_ylabel('Percentage (%)');fig.suptitle(f'Whole-night sleep staging | {label} (n={len(df)})')
    for ext in ['svg','png']:fig.savefig(output / f'Fig2a_{night}_sleep_stage_composite.{ext}',dpi=300,bbox_inches='tight')
    plt.close(fig)
    stats=pd.DataFrame(summary,columns=['panel','stage','n','mean_percent','SEM']);stats.to_csv(output / f'Fig2a_{night}_summary.csv',index=False);print(stats.to_string(index=False))
