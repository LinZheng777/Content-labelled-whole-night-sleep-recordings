"""Extract staged 30-second REM epochs and review them individually."""
import argparse
import os
import re
from pathlib import Path
from tempfile import TemporaryDirectory

import mne
import numpy as np
import pandas as pd

def save_labels(table, folder):
    tmp = folder / "rem_qc.tmp"
    table.to_csv(tmp, index=False)
    os.replace(tmp, folder / "rem_qc.csv")

def extract(files, staging, folder, subject, night, column):
    if folder.exists():
        raise FileExistsError(f"Choose a new output directory or resume with review: {folder}")
    if len(set(f.resolve() for f in files)) != len(files):
        raise ValueError("Duplicate EEG input.")
    readers = {".vhdr": mne.io.read_raw_brainvision, ".fif": mne.io.read_raw_fif,
               ".edf": mne.io.read_raw_edf, ".set": mne.io.read_raw_eeglab}
    raws = [readers[f.suffix.lower()](f, preload=False, verbose=False) for f in files]
    if any(r.ch_names != raws[0].ch_names or r.info["sfreq"] != raws[0].info["sfreq"] for r in raws):
        raise ValueError("Recording parts must share channels, order and sampling frequency.")
    stages = pd.read_csv(staging, sep=None, engine="python") if staging.suffix.lower() not in (".csv",".tsv") else pd.read_csv(staging, sep="\t" if staging.suffix.lower()==".tsv" else ",", skip_blank_lines=False)
    labels = stages[column].astype(str).str.strip().str.upper().replace(
        {"W":"0","WAKE":"0","N1":"1","N2":"2","N3":"3","R":"4","REM":"4"})
    codes = pd.to_numeric(labels, errors="raise").to_numpy()
    if not np.isin(codes, range(5)).all():
        raise ValueError("Expected W/N1/N2/N3/REM or 0/1/2/3/4.")
    fs = raws[0].info["sfreq"]
    size = round(30*fs)
    if not np.isclose(size,30*fs):
        raise ValueError("A 30-s epoch must contain an integer number of samples.")
    ends = np.cumsum([r.n_times for r in raws])
    complete, remainder = divmod(int(ends[-1]), size)
    if len(codes) not in {complete, complete + int(remainder>0)}:
        raise ValueError("Staging length differs from the whole-night EEG.")
    if "onset" in stages and not np.allclose(stages.onset,30*np.arange(len(stages))):
        raise ValueError("Expected contiguous staging starting at 0 seconds.")
    if len(codes)>complete and codes[-1]==4:
        raise ValueError("Final REM epoch has incomplete EEG; resolve the trailing stage before extraction.")
    indices = np.flatnonzero(codes[:complete]==4)
    if not len(indices):
        raise ValueError("No complete REM epochs.")
    picks = [i for i,(name,kind) in enumerate(zip(raws[0].ch_names,raws[0].get_channel_types()))
             if kind not in ("ecg","emg") and not re.search(r"ECG|EKG|EMG",name,re.I)]
    if not picks:
        raise ValueError("No review channels.")
    table = pd.DataFrame(dict(subject=subject,night=night,epoch_index_1based=indices+1,
                              onset=indices*30,duration=30,sleep_stage="REM",status="pending"))
    folder.parent.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=folder.parent) as temp:
        work = Path(temp)/"record"
        work.mkdir()
        data = np.lib.format.open_memmap(work/"rem.npy", mode="w+", dtype="float64",
                                         shape=(len(indices),len(picks),size))
        for j,idx in enumerate(indices):
            start = idx*size
            chunks = []
            for raw,left,right in zip(raws,np.r_[0,ends[:-1]],ends):
                a,b = max(start,left),min(start+size,right)
                if a<b:
                    chunks.append(raw.get_data(picks=picks,start=int(a-left),stop=int(b-left)))
            data[j] = np.concatenate(chunks,axis=1)
        data.flush()
        del data
        mne.io.write_info(work/"rem-info.fif",mne.pick_info(raws[0].info,picks))
        save_labels(table,work)
        work.rename(folder)
    return table

def load_record(folder):
    data = np.load(folder/"rem.npy",mmap_mode="r")
    info = mne.io.read_info(folder/"rem-info.fif",verbose=False)
    table = pd.read_csv(folder/"rem_qc.csv", dtype={"subject":str,"night":str})
    if data.shape != (len(table),len(info["ch_names"]),round(30*info["sfreq"])) or not table.epoch_index_1based.is_monotonic_increasing or table.epoch_index_1based.duplicated().any() or not table.status.isin(["pending","good","bad"]).all():
        raise ValueError("QC table and epoch data are inconsistent.")
    return data, info, table

def review(folder):
    import tkinter as tk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.figure import Figure
    data, info, table = load_record(folder)
    pending = np.flatnonzero(table.status=="pending")
    idx = int(pending[0]) if len(pending) else 0
    page = 0
    gain = 100.
    win = tk.Tk()
    win.title("REM epoch review")
    msg = tk.StringVar()
    tk.Label(win,textvariable=msg).pack()
    fig=Figure(figsize=(12,7))
    ax=fig.subplots()
    canvas=FigureCanvasTkAgg(fig,win)
    canvas.get_tk_widget().pack(fill="both",expand=True)
    bar=tk.Frame(win)
    bar.pack()
    def draw():
        row=table.iloc[idx]
        start=page*16
        traces=data[idx,start:start+16]*1e6
        ax.clear()
        t=np.arange(data.shape[-1])/info["sfreq"]
        for n,trace in enumerate(traces):
            ax.plot(t,(trace-np.median(trace))/gain-n,lw=.5,color="black")
        ax.set(yticks=-np.arange(len(traces)),yticklabels=info["ch_names"][start:start+16],
               xlim=(0,30),ylim=(-len(traces),1),xlabel="Time within epoch (s)")
        fig.tight_layout()
        msg.set(f"{row.subject} | {row.night} | REM {idx+1}/{len(table)} | original epoch {row.epoch_index_1based} | onset {row.onset} s | {row.status} | {gain:g} µV/spacing | pending {(table.status=='pending').sum()}")
        canvas.draw()
    def move(step):
        nonlocal idx,page
        idx=min(len(table)-1,max(0,idx+step))
        page=0
        draw()
    def mark(status):
        table.at[idx,"status"]=status
        save_labels(table,folder)
        move(1)
    def channels():
        nonlocal page
        page=(page+1)%int(np.ceil(data.shape[1]/16))
        draw()
    def scale(factor):
        nonlocal gain
        gain*=factor
        draw()
    for title,action in [("Previous",lambda:move(-1)),("Good / keep",lambda:mark("good")),
                         ("Bad / reject",lambda:mark("bad")),("Next",lambda:move(1)),
                         ("Next channels",channels),("Zoom +",lambda:scale(.5)),("Zoom −",lambda:scale(2)),
                         ("Save and close",win.destroy)]:
        tk.Button(bar,text=title,command=action).pack(side="left")
    draw()
    win.mainloop()

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    commands=parser.add_subparsers(dest="command",required=True)
    new=commands.add_parser("extract")
    new.add_argument("--eeg",nargs="+",required=True,type=Path,help="Whole-night parts in acquisition order")
    new.add_argument("--staging",required=True,type=Path)
    new.add_argument("--column",default="Stage")
    new.add_argument("--subject",required=True)
    new.add_argument("--night",required=True)
    new.add_argument("--output",required=True,type=Path)
    new.add_argument("--extract-only",action="store_true")
    commands.add_parser("review").add_argument("folder",type=Path)
    args=parser.parse_args()
    if args.command=="extract":
        extract(args.eeg,args.staging,args.output,args.subject,args.night,args.column)
        if not args.extract_only:
            review(args.output)
    else:
        review(args.folder)

