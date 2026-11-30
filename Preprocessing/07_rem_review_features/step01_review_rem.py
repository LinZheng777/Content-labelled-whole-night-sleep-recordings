"""Two-stage REM EEG preprocessing, manual QC, and PSD-ready export.

Stage 1 (QC):
  * Read the original continuous EEG.
  * Apply a zero-phase FIR 0.1-40 Hz band-pass filter to EEG channels.
  * Average re-reference EEG channels to M1 and M2.
  * Extract complete 30-s REM epochs and visually label each epoch good/bad.

Stage 2 (PSD-ready export):
  * Reopen the ORIGINAL source EEG files (not the Stage-1 filtered data).
  * Apply a fresh zero-phase FIR 0.5-45 Hz band-pass filter.
  * Average re-reference EEG channels to M1 and M2.
  * Export only epochs labelled "good"; bad and pending epochs are not exported.

For both stages, each epoch is processed with up to 60 s of continuous context
on either side, then only the central 30 s are retained. Input recording parts
must be consecutive and have identical channel order and sampling frequency.
Source recordings are never modified.
"""

import argparse
import json
import os
import re
from pathlib import Path
from tempfile import TemporaryDirectory

import mne
import numpy as np
import pandas as pd


QC_FILTER_LOW_HZ = 0.1
QC_FILTER_HIGH_HZ = 40.0
PSD_FILTER_LOW_HZ = 0.5
PSD_FILTER_HIGH_HZ = 45.0
FILTER_CONTEXT_SECONDS = 60.0
REFERENCE_CHANNELS = ("M1", "M2")
EPOCH_SECONDS = 30


def _reader_for(path):
    readers = {
        ".vhdr": mne.io.read_raw_brainvision,
        ".fif": mne.io.read_raw_fif,
        ".edf": mne.io.read_raw_edf,
        ".set": mne.io.read_raw_eeglab,
    }
    reader = readers.get(path.suffix.lower())
    if reader is None:
        raise ValueError(
            f"Unsupported EEG file format: {path}. "
            f"Supported formats: {', '.join(readers)}"
        )
    return reader


def _open_raws(files):
    files = [Path(f) for f in files]
    if not files:
        raise ValueError("At least one EEG source file is required.")
    if len(set(f.resolve() for f in files)) != len(files):
        raise ValueError("Duplicate EEG input files were supplied.")

    raws = []
    try:
        for file in files:
            if not file.exists():
                raise FileNotFoundError(file)
            raws.append(_reader_for(file)(file, preload=False, verbose=False))

        first = raws[0]
        for i, raw in enumerate(raws[1:], start=2):
            if raw.ch_names != first.ch_names:
                raise ValueError(
                    f"Input part {i} has a different channel list/order. "
                    "All parts must have identical channel names and order."
                )
            if not np.isclose(raw.info["sfreq"], first.info["sfreq"]):
                raise ValueError(
                    f"Input part {i} has a different sampling frequency. "
                    "All parts must have the same sampling frequency."
                )
        return raws
    except Exception:
        for raw in raws:
            raw.close()
        raise


def _read_staging(staging_path, column):
    path = Path(staging_path)
    suffix = path.suffix.lower()
    if suffix == ".tsv":
        stages = pd.read_csv(path, sep="\t", skip_blank_lines=False)
    elif suffix == ".csv":
        stages = pd.read_csv(path, sep=",", skip_blank_lines=False)
    else:
        stages = pd.read_csv(path, sep=None, engine="python", skip_blank_lines=False)

    if column not in stages.columns:
        raise ValueError(
            f"Staging column '{column}' was not found. "
            f"Available columns: {list(stages.columns)}"
        )

    labels = stages[column].astype(str).str.strip().str.upper()
    labels = labels.replace(
        {
            "W": "0",
            "WAKE": "0",
            "N1": "1",
            "N2": "2",
            "N3": "3",
            "R": "4",
            "REM": "4",
        }
    )
    try:
        codes = pd.to_numeric(labels, errors="raise").to_numpy(dtype=int)
    except Exception as exc:
        raise ValueError(
            "Staging values must be W/N1/N2/N3/REM or numeric codes 0/1/2/3/4."
        ) from exc

    if not np.isin(codes, [0, 1, 2, 3, 4]).all():
        raise ValueError("Unexpected sleep-stage code; expected 0/1/2/3/4.")
    if "onset" in stages.columns:
        onset = pd.to_numeric(stages["onset"], errors="raise").to_numpy()
        expected = EPOCH_SECONDS * np.arange(len(stages))
        if not np.allclose(onset, expected):
            raise ValueError(
                "The staging 'onset' column is not contiguous 30-s scoring "
                "starting at 0 s. Please verify staging alignment."
            )
    return stages, codes


def _find_reference_channels(raw):
    """Return the exact M1/M2 channel names and indices; both must be EEG."""
    name_to_indices = {}
    for index, name in enumerate(raw.ch_names):
        name_to_indices.setdefault(name.strip().upper(), []).append(index)

    ref_names = []
    ref_indices = []
    for wanted in REFERENCE_CHANNELS:
        matches = name_to_indices.get(wanted, [])
        if len(matches) != 1:
            raise ValueError(
                f"Expected exactly one mastoid channel named {wanted}; "
                f"found {len(matches)}. Available channels: {raw.ch_names}"
            )
        index = matches[0]
        kind = raw.get_channel_types(picks=[index])[0]
        if kind != "eeg":
            raise ValueError(
                f"{raw.ch_names[index]} is typed as '{kind}', not 'eeg'. "
                "Set M1 and M2 to EEG channel type before running."
            )
        if raw.ch_names[index] in raw.info["bads"]:
            raise ValueError(
                f"{raw.ch_names[index]} is marked bad and cannot be used "
                "for the M1/M2 average reference."
            )
        ref_names.append(raw.ch_names[index])
        ref_indices.append(index)
    return ref_names, ref_indices


def _read_interval(raws, cumulative_ends, start, stop, picks):
    """Read a sample interval across consecutive input files."""
    chunks = []
    left_edges = np.r_[0, cumulative_ends[:-1]]
    for raw, left, right in zip(raws, left_edges, cumulative_ends):
        a = max(int(start), int(left))
        b = min(int(stop), int(right))
        if a < b:
            chunks.append(
                raw.get_data(
                    picks=picks,
                    start=int(a - left),
                    stop=int(b - left),
                    verbose=False,
                )
            )
    if not chunks:
        raise RuntimeError(f"No samples found in interval [{start}, {stop}).")
    result = np.concatenate(chunks, axis=1)
    expected = int(stop) - int(start)
    if result.shape[1] != expected:
        raise RuntimeError(
            f"Could not reconstruct interval [{start}, {stop}): "
            f"expected {expected} samples, got {result.shape[1]}."
        )
    return result


def _validate_staging_length(raws, codes):
    fs = float(raws[0].info["sfreq"])
    size_float = EPOCH_SECONDS * fs
    size = round(size_float)
    if not np.isclose(size, size_float):
        raise ValueError("A 30-s epoch does not contain an integer sample count.")

    cumulative_ends = np.cumsum([raw.n_times for raw in raws])
    total_samples = int(cumulative_ends[-1])
    complete, remainder = divmod(total_samples, size)
    allowed_lengths = {complete}
    if remainder:
        allowed_lengths.add(complete + 1)
    if len(codes) not in allowed_lengths:
        raise ValueError(
            f"Staging has {len(codes)} rows, but EEG duration supports "
            f"{complete} complete 30-s epochs"
            + (f" plus one partial epoch ({remainder} samples)." if remainder else ".")
        )
    if remainder and len(codes) == complete + 1 and codes[-1] == 4:
        raise ValueError(
            "The final REM stage is incomplete in the EEG recording; "
            "resolve the trailing stage before extraction."
        )
    return fs, size, cumulative_ends, total_samples, complete


def _save_table(table, folder):
    tmp = folder / "rem_qc.tmp"
    table.to_csv(tmp, index=False)
    os.replace(tmp, folder / "rem_qc.csv")


def _filter_and_reference(segment, filter_low, filter_high, reference_names):
    eeg_picks = mne.pick_types(segment.info, eeg=True, exclude=[])
    if len(eeg_picks) == 0:
        raise ValueError("No EEG channels were found.")
    segment.filter(
        l_freq=filter_low,
        h_freq=filter_high,
        picks=eeg_picks,
        method="fir",
        phase="zero",
        fir_design="firwin",
        filter_length="auto",
        l_trans_bandwidth="auto",
        h_trans_bandwidth="auto",
        fir_window="hamming",
        pad="reflect_limited",
        n_jobs=1,
        verbose=False,
    )
    segment.set_eeg_reference(
        ref_channels=list(reference_names),
        ch_type="eeg",
        projection=False,
        verbose=False,
    )
    return eeg_picks


def extract_qc(files, staging, folder, subject, night, column):
    """Create 0.1-40 Hz data for manual QC; no PSD data are created here."""
    folder = Path(folder)
    if folder.exists():
        raise FileExistsError(
            f"QC output folder already exists: {folder}. "
            "Use the review command to continue an existing QC session."
        )

    raws = _open_raws(files)
    try:
        stages, codes = _read_staging(staging, column)
        fs, size, cumulative_ends, total_samples, complete = (
            _validate_staging_length(raws, codes)
        )
        if fs <= 2 * QC_FILTER_HIGH_HZ:
            raise ValueError(
                f"Sampling frequency {fs:g} Hz is too low for the "
                f"{QC_FILTER_HIGH_HZ:g}-Hz QC low-pass."
            )

        indices = np.flatnonzero(codes[:complete] == 4)
        if not len(indices):
            raise ValueError("No complete REM epochs were found.")

        ref_names, ref_indices = _find_reference_channels(raws[0])
        ref_set = set(ref_indices)
        eeg_picks = mne.pick_types(raws[0].info, eeg=True, exclude=[])
        if not set(ref_indices).issubset(set(eeg_picks)):
            raise ValueError("M1 and M2 must both be EEG channels.")

        # Preserve the previous QC display rule: exclude ECG/EMG and M1/M2.
        review_picks = [
            i
            for i, (name, kind) in enumerate(
                zip(raws[0].ch_names, raws[0].get_channel_types())
            )
            if kind not in ("ecg", "emg")
            and not re.search(r"ECG|EKG|EMG", name, re.I)
            and i not in ref_set
        ]
        if not review_picks:
            raise ValueError("No channels remain for the visual QC display.")

        work_picks = sorted(set(eeg_picks).union(review_picks))
        work_index = {original: local for local, original in enumerate(work_picks)}
        review_local_picks = [work_index[i] for i in review_picks]

        table = pd.DataFrame(
            {
                "subject": subject,
                "night": night,
                "epoch_index_1based": indices + 1,
                "onset": indices * EPOCH_SECONDS,
                "duration": EPOCH_SECONDS,
                "sleep_stage": "REM",
                "status": "pending",
            }
        )

        folder.parent.mkdir(parents=True, exist_ok=True)
        context_samples = round(FILTER_CONTEXT_SECONDS * fs)

        with TemporaryDirectory(dir=folder.parent) as temp:
            work = Path(temp) / "qc_record"
            work.mkdir()
            data = np.lib.format.open_memmap(
                work / "rem_qc_0.1-40Hz.npy",
                mode="w+",
                dtype="float64",
                shape=(len(indices), len(review_picks), size),
            )
            qc_info = None

            for row_index, epoch_index in enumerate(indices):
                epoch_start = int(epoch_index * size)
                epoch_stop = epoch_start + size
                context_start = max(0, epoch_start - context_samples)
                context_stop = min(total_samples, epoch_stop + context_samples)

                segment_data = _read_interval(
                    raws, cumulative_ends, context_start, context_stop, work_picks
                )
                segment_info = mne.pick_info(raws[0].info, work_picks)
                segment = mne.io.RawArray(
                    segment_data, segment_info, verbose=False
                )
                _filter_and_reference(
                    segment, QC_FILTER_LOW_HZ, QC_FILTER_HIGH_HZ, ref_names
                )

                crop_start = epoch_start - context_start
                epoch_data = segment.get_data(
                    picks=review_local_picks,
                    start=crop_start,
                    stop=crop_start + size,
                    verbose=False,
                )
                if epoch_data.shape != (len(review_picks), size):
                    raise RuntimeError(
                        f"Unexpected QC epoch shape {epoch_data.shape}; "
                        f"expected {(len(review_picks), size)}."
                    )
                data[row_index] = epoch_data
                if qc_info is None:
                    qc_info = mne.pick_info(segment.info, review_local_picks)

            data.flush()
            del data
            mne.io.write_info(work / "rem_qc_info.fif", qc_info)
            _save_table(table, work)

            metadata = {
                "stage": "manual_epoch_quality_control",
                "filter": {
                    "type": "zero-phase FIR band-pass",
                    "low_cutoff_hz": QC_FILTER_LOW_HZ,
                    "high_cutoff_hz": QC_FILTER_HIGH_HZ,
                    "fir_design": "firwin",
                    "filter_length": "auto",
                    "window": "hamming",
                    "padding": "reflect_limited",
                    "applied_to": "EEG channels",
                },
                "reference": {
                    "method": "average mastoid reference",
                    "channels": ref_names,
                    "applied_to": "EEG channels",
                    "M1_M2_excluded_from_QC_display": True,
                },
                "epoching": {
                    "stage": "REM",
                    "duration_seconds": EPOCH_SECONDS,
                    "context_seconds_each_side": FILTER_CONTEXT_SECONDS,
                },
                "note": (
                    "This 0.1-40 Hz dataset is for visual bad-epoch identification "
                    "only. It must NOT be used for the manuscript's PSD analysis. "
                    "After QC, run the finalize command, which reopens the original "
                    "EEG files and independently filters them at 0.5-45 Hz."
                ),
                "source_files": [str(Path(f).resolve()) for f in files],
            }
            with open(work / "processing.json", "w", encoding="utf-8") as f:
                json.dump(metadata, f, ensure_ascii=False, indent=2)
            work.rename(folder)

        print(f"QC data and labels saved to: {folder}")
        print(f"REM epochs to review: {len(table)}")
        return table
    finally:
        for raw in raws:
            raw.close()


def load_qc_record(folder):
    folder = Path(folder)
    # Also accept the output names created by the immediately preceding
    # single-stage script, so already-completed manual labels can be reused.
    new_data_path = folder / "rem_qc_0.1-40Hz.npy"
    new_info_path = folder / "rem_qc_info.fif"
    legacy_data_path = folder / "rem.npy"
    legacy_info_path = folder / "rem-info.fif"
    if new_data_path.exists() and new_info_path.exists():
        data_path, info_path = new_data_path, new_info_path
    elif legacy_data_path.exists() and legacy_info_path.exists():
        data_path, info_path = legacy_data_path, legacy_info_path
    else:
        raise FileNotFoundError(
            "QC data/info files were not found. Expected either "
            "'rem_qc_0.1-40Hz.npy' + 'rem_qc_info.fif' (new format) or "
            "'rem.npy' + 'rem-info.fif' (previous script format)."
        )
    table_path = folder / "rem_qc.csv"
    if not table_path.exists():
        raise FileNotFoundError(f"Required QC label file is missing: {table_path}")

    data = np.load(data_path, mmap_mode="r")
    info = mne.io.read_info(info_path, verbose=False)
    table = pd.read_csv(
        table_path,
        dtype={"subject": str, "night": str},
    )
    expected_shape = (
        len(table),
        len(info["ch_names"]),
        round(EPOCH_SECONDS * info["sfreq"]),
    )
    if data.shape != expected_shape:
        raise ValueError(
            f"QC data shape {data.shape} does not match metadata {expected_shape}."
        )
    if (
        not table["epoch_index_1based"].is_monotonic_increasing
        or table["epoch_index_1based"].duplicated().any()
        or not table["status"].isin(["pending", "good", "bad"]).all()
    ):
        raise ValueError("QC labels are inconsistent or contain invalid statuses.")
    return data, info, table


def review(folder):
    """Open/resume the existing 30-s epoch Good/Bad visual QC interface."""
    import tkinter as tk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.figure import Figure

    folder = Path(folder)
    data, info, table = load_qc_record(folder)
    pending = np.flatnonzero(table.status.to_numpy() == "pending")
    idx = int(pending[0]) if len(pending) else 0
    page = 0
    gain = 100.0

    win = tk.Tk()
    win.title("REM epoch review | QC 0.1-40 Hz | M1/M2 average reference")
    msg = tk.StringVar()
    tk.Label(win, textvariable=msg).pack()

    fig = Figure(figsize=(12, 7))
    ax = fig.subplots()
    canvas = FigureCanvasTkAgg(fig, win)
    canvas.get_tk_widget().pack(fill="both", expand=True)
    bar = tk.Frame(win)
    bar.pack()

    def draw():
        row = table.iloc[idx]
        start = page * 16
        traces = data[idx, start : start + 16] * 1e6
        ax.clear()
        t = np.arange(data.shape[-1]) / info["sfreq"]
        for n, trace in enumerate(traces):
            ax.plot(
                t,
                (trace - np.median(trace)) / gain - n,
                lw=0.5,
                color="black",
            )
        names = info["ch_names"][start : start + 16]
        ax.set(
            yticks=-np.arange(len(traces)),
            yticklabels=names,
            xlim=(0, EPOCH_SECONDS),
            ylim=(-len(traces), 1),
            xlabel="Time within epoch (s)",
        )
        fig.tight_layout()
        msg.set(
            f"{row.subject} | {row.night} | REM {idx+1}/{len(table)} | "
            f"original epoch {row.epoch_index_1based} | onset {row.onset} s | "
            f"{row.status} | {gain:g} µV/spacing | "
            f"pending {(table.status == 'pending').sum()}"
        )
        canvas.draw()

    def move(step):
        nonlocal idx, page
        idx = min(len(table) - 1, max(0, idx + step))
        page = 0
        draw()

    def mark(status):
        table.at[idx, "status"] = status
        _save_table(table, folder)
        move(1)

    def next_channels():
        nonlocal page
        page = (page + 1) % max(1, int(np.ceil(data.shape[1] / 16)))
        draw()

    def scale(factor):
        nonlocal gain
        gain *= factor
        draw()

    for title, action in [
        ("Previous", lambda: move(-1)),
        ("Good / keep", lambda: mark("good")),
        ("Bad / reject", lambda: mark("bad")),
        ("Next", lambda: move(1)),
        ("Next channels", next_channels),
        ("Zoom +", lambda: scale(0.5)),
        ("Zoom −", lambda: scale(2)),
        ("Save and close", win.destroy),
    ]:
        tk.Button(bar, text=title, command=action).pack(side="left")

    draw()
    win.mainloop()


def finalize_psd_data(files, staging, qc_folder, output_folder, column):
    """Reopen original EEG and export only QC-good epochs after 0.5-45 Hz filtering."""
    qc_folder = Path(qc_folder)
    output_folder = Path(output_folder)
    if output_folder.exists():
        raise FileExistsError(
            f"PSD output folder already exists: {output_folder}. "
            "Choose a new output path to avoid overwriting previous results."
        )

    # Read QC table and confirm every REM epoch has been reviewed.
    _, _, qc_table = load_qc_record(qc_folder)
    pending_count = int((qc_table.status == "pending").sum())
    if pending_count:
        raise ValueError(
            f"QC is not complete: {pending_count} REM epochs are still pending. "
            "Review all epochs as good or bad before running finalize."
        )
    good_table = qc_table.loc[qc_table.status == "good"].copy()
    if good_table.empty:
        raise ValueError("No REM epochs are labelled good; nothing to export.")

    raws = _open_raws(files)
    try:
        stages, codes = _read_staging(staging, column)
        fs, size, cumulative_ends, total_samples, complete = (
            _validate_staging_length(raws, codes)
        )
        if fs <= 2 * PSD_FILTER_HIGH_HZ:
            raise ValueError(
                f"Sampling frequency {fs:g} Hz must be greater than "
                f"{2 * PSD_FILTER_HIGH_HZ:g} Hz for the 45-Hz low-pass."
            )

        ref_names, ref_indices = _find_reference_channels(raws[0])
        eeg_picks = mne.pick_types(raws[0].info, eeg=True, exclude=[])
        if not set(ref_indices).issubset(set(eeg_picks)):
            raise ValueError("M1 and M2 must both be EEG channels.")

        # Final PSD-ready output contains EEG channels except the reference
        # electrodes themselves. M1/M2 still contribute to the reference.
        output_picks = [i for i in eeg_picks if i not in set(ref_indices)]
        if not output_picks:
            raise ValueError("No EEG channels remain after excluding M1/M2.")
        work_picks = list(eeg_picks)
        work_index = {original: local for local, original in enumerate(work_picks)}
        output_local_picks = [work_index[i] for i in output_picks]

        # Verify the QC epoch index/onset mapping against the supplied original
        # staging and EEG duration before using the labels to select data.
        good_table["epoch_index_1based"] = pd.to_numeric(
            good_table["epoch_index_1based"], errors="raise"
        ).astype(int)
        good_table["onset"] = pd.to_numeric(
            good_table["onset"], errors="raise"
        )
        if good_table["epoch_index_1based"].duplicated().any():
            raise ValueError("Duplicate epoch indices found in the QC table.")
        for row in good_table.itertuples(index=False):
            epoch_idx = int(row.epoch_index_1based) - 1
            if epoch_idx < 0 or epoch_idx >= complete:
                raise ValueError(
                    f"QC epoch index {row.epoch_index_1based} is outside "
                    "the complete EEG recording."
                )
            if codes[epoch_idx] != 4:
                raise ValueError(
                    f"QC epoch {row.epoch_index_1based} is not REM in the "
                    "supplied staging file. Check that the original staging "
                    "file is the same one used for QC."
                )
            expected_onset = epoch_idx * EPOCH_SECONDS
            if not np.isclose(float(row.onset), expected_onset):
                raise ValueError(
                    f"Onset mismatch for QC epoch {row.epoch_index_1based}: "
                    f"QC says {row.onset}, expected {expected_onset} s."
                )

        good_table = good_table.sort_values("epoch_index_1based").reset_index(drop=True)
        indices = good_table["epoch_index_1based"].to_numpy(dtype=int) - 1
        context_samples = round(FILTER_CONTEXT_SECONDS * fs)

        output_folder.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=output_folder.parent) as temp:
            work = Path(temp) / "psd_ready"
            work.mkdir()
            output_data = np.lib.format.open_memmap(
                work / "clean_rem_0.5-45Hz.npy",
                mode="w+",
                dtype="float64",
                shape=(len(indices), len(output_picks), size),
            )
            output_info = None

            for output_row, epoch_idx in enumerate(indices):
                epoch_start = int(epoch_idx * size)
                epoch_stop = epoch_start + size
                context_start = max(0, epoch_start - context_samples)
                context_stop = min(total_samples, epoch_stop + context_samples)

                # Critical: data are read again from the ORIGINAL source files.
                # The 0.1-40 Hz QC array is never used in this PSD branch.
                segment_data = _read_interval(
                    raws, cumulative_ends, context_start, context_stop, work_picks
                )
                segment_info = mne.pick_info(raws[0].info, work_picks)
                segment = mne.io.RawArray(
                    segment_data, segment_info, verbose=False
                )
                _filter_and_reference(
                    segment, PSD_FILTER_LOW_HZ, PSD_FILTER_HIGH_HZ, ref_names
                )

                crop_start = epoch_start - context_start
                epoch_data = segment.get_data(
                    picks=output_local_picks,
                    start=crop_start,
                    stop=crop_start + size,
                    verbose=False,
                )
                if epoch_data.shape != (len(output_picks), size):
                    raise RuntimeError(
                        f"Unexpected PSD epoch shape {epoch_data.shape}; "
                        f"expected {(len(output_picks), size)}."
                    )
                output_data[output_row] = epoch_data
                if output_info is None:
                    output_info = mne.pick_info(segment.info, output_local_picks)

            output_data.flush()
            del output_data
            mne.io.write_info(work / "clean_rem_info.fif", output_info)

            manifest_columns = [
                "subject",
                "night",
                "epoch_index_1based",
                "onset",
                "duration",
                "sleep_stage",
                "status",
            ]
            good_table[manifest_columns].to_csv(
                work / "epoch_manifest.csv", index=False
            )

            metadata = {
                "purpose": "PSD-ready clean REM EEG epochs",
                "source": "Original unfiltered EEG source files reopened after QC",
                "filter": {
                    "type": "fresh zero-phase FIR band-pass",
                    "low_cutoff_hz": PSD_FILTER_LOW_HZ,
                    "high_cutoff_hz": PSD_FILTER_HIGH_HZ,
                    "fir_design": "firwin",
                    "filter_length": "auto",
                    "window": "hamming",
                    "padding": "reflect_limited",
                    "applied_to": "all EEG channels, including M1 and M2",
                },
                "reference": {
                    "method": "average mastoid reference",
                    "channels": ref_names,
                    "applied_to": "all EEG channels",
                    "M1_M2_excluded_from_exported_channel_array": True,
                },
                "epoching": {
                    "stage": "REM",
                    "duration_seconds": EPOCH_SECONDS,
                    "context_seconds_each_side": FILTER_CONTEXT_SECONDS,
                    "selection": "Only epochs labelled good in rem_qc.csv",
                    "bad_and_pending_epochs_exported": False,
                },
                "qc_summary": {
                    "total_rem_epochs": int(len(qc_table)),
                    "good_epochs": int((qc_table.status == "good").sum()),
                    "bad_epochs": int((qc_table.status == "bad").sum()),
                    "pending_epochs": int((qc_table.status == "pending").sum()),
                },
                "data_array": {
                    "file": "clean_rem_0.5-45Hz.npy",
                    "dimensions": [
                        "good_REM_epochs",
                        "EEG_channels_excluding_M1_M2",
                        "samples_per_30s_epoch",
                    ],
                    "sampling_frequency_hz": fs,
                    "units": "Volts",
                },
                "important_analysis_note": (
                    "Use this 0.5-45 Hz output for PSD, absolute band power, "
                    "relative power with a 0.5-45 Hz denominator, and TAR. "
                    "Do not calculate these measures from the 0.1-40 Hz QC data."
                ),
                "source_files": [str(Path(f).resolve()) for f in files],
                "source_marked_bad_channels": list(raws[0].info["bads"]),
            }
            with open(work / "processing.json", "w", encoding="utf-8") as f:
                json.dump(metadata, f, ensure_ascii=False, indent=2)
            work.rename(output_folder)

        print(f"PSD-ready data saved to: {output_folder}")
        print(f"Good REM epochs exported: {len(good_table)}")
        print(f"Bad REM epochs excluded: {(qc_table.status == 'bad').sum()}")
        print(f"Pending REM epochs: 0")
        return good_table
    finally:
        for raw in raws:
            raw.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)

    new = commands.add_parser(
        "extract",
        help="Create 0.1-40 Hz data for manual REM epoch QC.",
    )
    new.add_argument("--eeg", nargs="+", required=True, type=Path)
    new.add_argument("--staging", required=True, type=Path)
    new.add_argument("--column", default="Stage")
    new.add_argument("--subject", required=True)
    new.add_argument("--night", required=True)
    new.add_argument("--output", required=True, type=Path)
    new.add_argument(
        "--extract-only",
        action="store_true",
        help="Create QC data without opening the GUI.",
    )

    rev = commands.add_parser("review", help="Review/resume manual QC.")
    rev.add_argument("folder", type=Path)

    fin = commands.add_parser(
        "finalize",
        help="Reopen original EEG, filter 0.5-45 Hz, and export QC-good REM epochs.",
    )
    fin.add_argument("--eeg", nargs="+", required=True, type=Path)
    fin.add_argument("--staging", required=True, type=Path)
    fin.add_argument("--column", default="Stage")
    fin.add_argument("--qc-folder", required=True, type=Path)
    fin.add_argument("--output", required=True, type=Path)

    args = parser.parse_args()

    if args.command == "extract":
        extract_qc(
            args.eeg,
            args.staging,
            args.output,
            args.subject,
            args.night,
            args.column,
        )
        if not args.extract_only:
            review(args.output)
    elif args.command == "review":
        review(args.folder)
    elif args.command == "finalize":
        finalize_psd_data(
            args.eeg,
            args.staging,
            args.qc_folder,
            args.output,
            args.column,
        )


if __name__ == "__main__":
    main()
