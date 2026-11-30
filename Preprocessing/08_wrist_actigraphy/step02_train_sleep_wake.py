"""Within-participant five-fold XGBoost evaluation and overnight refit predictions."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold


def evaluate(table):
    from xgboost import XGBClassifier

    columns = [f"feature_{i:02d}" for i in range(1, 61)]
    x = table[columns].to_numpy(dtype=float)
    stage = table["stage"].to_numpy()
    presleep = table["presleep"].to_numpy()
    if not np.isfinite(x).all() or not np.isin(stage, range(5)).all():
        raise ValueError("Expected finite features and stages 0 through 4.")
    if len(table) <= 120 or not np.array_equal(presleep, np.arange(len(table)) < 120):
        raise ValueError("Mark the first 120 epochs as presleep=1 and every overnight epoch as 0.")
    if np.any(stage[:120] != 0):
        raise ValueError("The pre-sleep hour must be labelled wake.")
    y = (stage != 0).astype(int)
    if np.bincount(y, minlength=2).min() < 5:
        raise ValueError("Each class requires at least five epochs.")

    def fit(indices):
        counts = np.bincount(y[indices], minlength=2)
        model = XGBClassifier(scale_pos_weight=counts[0]/counts[1], eval_metric="logloss",
                              random_state=42, n_jobs=1)
        return model.fit(x[indices], y[indices])

    scores = np.empty(len(y))
    folds = np.zeros(len(y), dtype=int)
    for fold, (train, test) in enumerate(StratifiedKFold(5, shuffle=True, random_state=42).split(x, y), 1):
        scores[test] = fit(train).predict_proba(x[test])[:, 1]
        folds[test] = fold
    refit = fit(np.arange(len(y)))
    evaluation = pd.DataFrame({"epoch_index_1based": np.arange(1,len(y)+1), "presleep": presleep,
                               "sleep": y, "fold": folds, "held_out_sleep_probability": scores})
    return evaluation, refit.predict(x[presleep == 0]), roc_auc_score(y, scores)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("epochs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result, overnight, auc = evaluate(pd.read_csv(args.epochs))
    args.output.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.output / "held_out_predictions.csv", index=False)
    np.savetxt(args.output / "overnight_predictions.csv", overnight, fmt="%d")
    print(f"Within-participant held-out AUC (including pre-sleep wake): {auc:.6f}")
