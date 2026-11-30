"""Compute one set of REM spectral features per reviewed participant/night."""
import argparse
from pathlib import Path

import mne
import numpy as np
import pandas as pd
from scipy.signal import welch
from step01_review_rem import load_record

def features(folder, faa_space="sensor"):
    data,info,table=load_record(folder)
    if (table.status=="pending").any():
        raise ValueError("Finish reviewing all REM epochs before extracting features.")
    good=np.flatnonzero(table.status=="good")
    if not len(good):
        raise ValueError("No retained REM epochs.")
    names=[s.upper() for s in info["ch_names"]]
    targets=["F3","F4","FZ","OZ"]
    if any(names.count(ch)!=1 for ch in targets):
        raise ValueError("Expected unique F3, F4, Fz and Oz channels.")
    if any(ch.upper() in targets for ch in info["bads"]):
        raise ValueError("A feature channel is marked bad. Check channel QC.")
    fs=info["sfreq"]
    if fs<90:
        raise ValueError("Broadband normalisation requires a Nyquist frequency of at least 45 Hz.")
    n=round(2*fs)
    if faa_space=="csd":
        # Apply the spatial CSD transform once to a channel identity matrix.
        eeg=[i for i,ch in enumerate(info["ch_names"])
             if mne.channel_type(info,i)=="eeg" and ch not in info["bads"]
             and "EOG" not in ch.upper() and ch.upper() not in ("M1","M2")]
        ni=mne.pick_info(info,eeg)
        identity=mne.io.RawArray(np.eye(len(eeg)),ni,verbose=False)
        identity.set_montage("standard_1020",match_case=False,on_missing="raise")
        spatial=mne.preprocessing.compute_current_source_density(identity,verbose=False)
        weights=spatial.get_data(picks=[info["ch_names"][names.index(ch)] for ch in targets[:2]])
    power_sum=None
    for i in good:
        signal=data[i,[names.index(ch) for ch in targets]].copy()
        if faa_space=="csd":
            signal[:2]=weights@data[i,eeg]
        f,p=welch(signal,fs=fs,window="hamming",nperseg=n,noverlap=round(fs),axis=-1)
        if not np.isfinite(p).all():
            raise ValueError(f"Non-finite PSD in original epoch {table.iloc[i].epoch_index_1based}")
        power_sum=p.copy() if power_sum is None else power_sum+p
    avg=power_sum/len(good)
    def band(lo,hi):
        return avg[:,(f>=lo)&(f<=hi)].sum(axis=1)*(f[1]-f[0])
    alpha,theta,total=band(8,13),band(4,8),band(.5,45)
    if min(alpha[0],alpha[1],alpha[3],total[2],total[3])<=0:
        raise ValueError("Zero power in a required channel or reference band.")
    rel_theta=theta[2]/total[2]
    rel_alpha=alpha[3]/total[3]
    return dict(subject=table.subject.iloc[0],night=table.night.iloc[0],
                rem_good=len(good),rem_bad=len(table)-len(good),rem_good_minutes=len(good)/2,
                faa_space=faa_space,FAA=np.log(alpha[1])-np.log(alpha[0]),
                Fz_relative_theta_pct=100*rel_theta,Oz_relative_alpha_pct=100*rel_alpha,
                theta_alpha_ratio=rel_theta/rel_alpha)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("--faa-space",choices=["sensor","csd"],default="sensor")
    args=p.parse_args()
    out=args.folder/f"rem_features_{args.faa_space}.csv"
    pd.DataFrame([features(args.folder,args.faa_space)]).to_csv(out,index=False)
    print(out)

