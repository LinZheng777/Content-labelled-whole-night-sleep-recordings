"""Extract REM spectral features from the 0.5-45 Hz PSD-ready dataset."""

import argparse
import json
from pathlib import Path

import mne
import numpy as np
import pandas as pd
from scipy.signal import welch


DATA_FILE = "clean_rem_0.5-45Hz.npy"
INFO_FILE = "clean_rem_info.fif"
MANIFEST_FILE = "epoch_manifest.csv"
PROCESSING_FILE = "processing.json"


def _load_psd_ready(folder):
    """Load and validate the PSD-ready output created by step01 finalize."""
    folder = Path(folder)
    paths = {
        "data": folder / DATA_FILE,
        "info": folder / INFO_FILE,
        "manifest": folder / MANIFEST_FILE,
        "processing": folder / PROCESSING_FILE,
    }
    missing = [str(path) for path in paths.values() if not path.exists()]
    if missing:
        raise FileNotFoundError(
            "PSD-ready files are missing. Run step01_review_rem_two_stage.py "
            "finalize first. Missing: " + "; ".join(missing)
        )

    with open(paths["processing"], "r", encoding="utf-8") as f:
        processing = json.load(f)

    filt = processing.get("filter", {})
    if (
        not np.isclose(float(filt.get("low_cutoff_hz", np.nan)), 0.5)
        or not np.isclose(float(filt.get("high_cutoff_hz", np.nan)), 45.0)
    ):
        raise ValueError(
            "The input is not marked as 0.5-45 Hz PSD-ready data. "
            "Do not calculate manuscript spectral features from the 0.1-40 Hz QC data."
        )

    reference = processing.get("reference", {})
    if (
        reference.get("method") != "average mastoid reference"
        or [str(x).upper() for x in reference.get("channels", [])] != ["M1", "M2"]
    ):
        raise ValueError(
            "Expected PSD-ready data with M1/M2 average reference. "
            "Check the step01 finalize output and processing.json."
        )

    data = np.load(paths["data"], mmap_mode="r")
    info = mne.io.read_info(paths["info"], verbose=False)
    manifest = pd.read_csv(
        paths["manifest"],
        dtype={"subject": str, "night": str},
    )

    expected_shape = (
        len(manifest),
        len(info["ch_names"]),
        round(30 * info["sfreq"]),
    )
    if data.shape != expected_shape:
        raise ValueError(
            f"PSD-ready array shape {data.shape} does not match metadata "
            f"{expected_shape}."
        )
    if manifest.empty:
        raise ValueError("The PSD-ready manifest contains no good REM epochs.")
    if "status" not in manifest or not (manifest["status"] == "good").all():
        raise ValueError("The PSD-ready manifest must contain only good epochs.")
    if manifest["epoch_index_1based"].duplicated().any():
        raise ValueError("Duplicate original epoch indices in the PSD manifest.")
    if not np.allclose(manifest["duration"].to_numpy(dtype=float), 30):
        raise ValueError("Expected 30-second REM epochs in the PSD manifest.")

    summary = processing.get("qc_summary", {})
    if summary:
        if int(summary.get("good_epochs", -1)) != len(manifest):
            raise ValueError(
                "QC summary and PSD manifest disagree about the number of good epochs."
            )
        if int(summary.get("pending_epochs", 0)) != 0:
            raise ValueError("The QC summary still contains pending epochs.")
    else:
        # Compatibility with PSD-ready folders created before qc_summary was added.
        summary = {
            "total_rem_epochs": len(manifest),
            "good_epochs": len(manifest),
            "bad_epochs": 0,
            "pending_epochs": 0,
        }

    return data, info, manifest, processing, summary


def _csd_weights(info, eeg_indices, target_names):
    """Build a CSD spatial transform for the F3/F4 FAA channels."""
    eeg_info = mne.pick_info(info, eeg_indices)
    identity = mne.io.RawArray(
        np.eye(len(eeg_indices)),
        eeg_info,
        verbose=False,
    )
    identity.set_montage(
        "standard_1020",
        match_case=False,
        on_missing="raise",
    )
    spatial = mne.preprocessing.compute_current_source_density(
        identity,
        verbose=False,
    )
    weights = spatial.get_data(picks=list(target_names))
    return weights, eeg_info


def features(folder, faa_space="sensor"):
    data, info, manifest, processing, summary = _load_psd_ready(folder)

    names = [name.upper() for name in info["ch_names"]]
    targets = ["F3", "F4", "FZ", "OZ"]
    if any(names.count(channel) != 1 for channel in targets):
        raise ValueError("Expected unique F3, F4, Fz and Oz channels.")
    bads = [str(ch).upper() for ch in info["bads"]]
    if any(channel in bads for channel in targets):
        raise ValueError("A feature channel is marked bad. Check channel QC.")

    fs = float(info["sfreq"])
    if fs < 90:
        raise ValueError(
            "Broadband normalisation requires a Nyquist frequency of at least 45 Hz."
        )

    nperseg = round(2 * fs)
    noverlap = round(fs)
    target_indices = [names.index(channel) for channel in targets]

    eeg_indices = [
        i
        for i, channel in enumerate(info["ch_names"])
        if mne.channel_type(info, i) == "eeg"
        and str(channel).upper() not in bads
        and "EOG" not in str(channel).upper()
    ]
    if faa_space == "csd":
        eeg_names = [info["ch_names"][i] for i in eeg_indices]
        if any(target not in [name.upper() for name in eeg_names] for target in targets[:2]):
            raise ValueError("F3 and F4 must be usable EEG channels for CSD FAA.")
        target_names_exact = [info["ch_names"][target_indices[i]] for i in range(2)]
        weights, _ = _csd_weights(info, eeg_indices, target_names_exact)
        if weights.shape != (2, len(eeg_indices)):
            raise RuntimeError(
                f"Unexpected CSD transform shape {weights.shape}; "
                f"expected {(2, len(eeg_indices))}."
            )
    power_sum = None
    for row in range(data.shape[0]):
        signal = np.asarray(data[row, target_indices], dtype=float).copy()

        if faa_space == "csd":
            all_eeg = np.asarray(data[row, eeg_indices], dtype=float)
            signal[:2] = weights @ all_eeg

        frequencies, power = welch(
            signal,
            fs=fs,
            window="hamming",
            nperseg=nperseg,
            noverlap=noverlap,
            axis=-1,
        )
        if not np.isfinite(power).all():
            epoch_id = manifest.iloc[row]["epoch_index_1based"]
            raise ValueError(f"Non-finite PSD in original REM epoch {epoch_id}.")
        power_sum = power.copy() if power_sum is None else power_sum + power

    average_power = power_sum / data.shape[0]
    frequency_step = frequencies[1] - frequencies[0]

    def band_power(low, high):
        mask = (frequencies >= low) & (frequencies <= high)
        if not mask.any():
            raise ValueError(f"No PSD bins found in {low:g}-{high:g} Hz.")
        return average_power[:, mask].sum(axis=1) * frequency_step

    alpha = band_power(8, 13)
    theta = band_power(4, 8)
    total = band_power(0.5, 45)

    required = [alpha[0], alpha[1], alpha[3], total[2], total[3]]
    if not np.isfinite(required).all() or min(required) <= 0:
        raise ValueError("Zero or invalid power in a required channel or reference band.")

    relative_theta = theta[2] / total[2]
    relative_alpha = alpha[3] / total[3]

    subject_values = manifest["subject"].dropna().unique()
    night_values = manifest["night"].dropna().unique()
    if len(subject_values) != 1 or len(night_values) != 1:
        raise ValueError(
            "The manifest must contain data for exactly one participant and one night."
        )

    return {
        "subject": subject_values[0],
        "night": night_values[0],
        "rem_good": int(summary["good_epochs"]),
        "rem_bad": int(summary["bad_epochs"]),
        "rem_good_minutes": int(summary["good_epochs"]) * 0.5,
        "faa_space": faa_space,
        "FAA": float(np.log(alpha[1]) - np.log(alpha[0])),
        "Fz_relative_theta_pct": float(100 * relative_theta),
        "Oz_relative_alpha_pct": float(100 * relative_alpha),
        "theta_alpha_ratio": float(relative_theta / relative_alpha),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "folder",
        type=Path,
        help="PSD-ready output folder created by step01 finalize",
    )
    parser.add_argument(
        "--faa-space",
        choices=["sensor", "csd"],
        default="sensor",
        help="Calculate FAA in sensor space (default) or CSD space.",
    )
    args = parser.parse_args()

    output = args.folder / f"rem_features_{args.faa_space}.csv"
    result = features(args.folder, args.faa_space)
    pd.DataFrame([result]).to_csv(output, index=False)
    print(f"Features saved to: {output}")
