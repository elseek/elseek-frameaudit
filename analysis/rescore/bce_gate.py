"""The reproduction check: ScanNet's own cross-validation AUCPR on its BCE task.

The five folds are pooled the way `transfer_learning_train.py` pools them and
the curve is drawn by `train.make_PR_curves`, imported from the repository
rather than rewritten, so the figure compared with the published one is the
one the authors' own code produces. The second computation below repeats the
two scikit-learn calls that function makes, at full precision rather than the
three decimals its legend carries; the two are printed together and a
disagreement would be a fault in this file.
"""
import os
import pickle
import sys

import numpy as np

S = os.environ["SCANNET_DIR"]
sys.path.insert(0, S)
os.chdir(S)

from train import make_PR_curves                              # noqa: E402

CACHE = os.environ["MEASURE_CACHE"]
REPRO = os.path.join(CACHE, "bce_repro")
TARGET = 0.178
TOL = 0.02


def main():
    preds, labels, weights, failed, origins = [], [], [], 0, 0
    for k in range(1, 6):
        path = os.path.join(REPRO, "fold%d.pkl" % k)
        if not os.path.exists(path):
            raise SystemExit("fold %d not computed yet" % k)
        d = pickle.load(open(path, "rb"))
        preds.append(d["pred"])
        labels.append(d["labels"])
        weights.append(d["weights"])
        failed += len(d["failed"])
        origins += d["n_origins"]
        print("fold %d: %d chains, %d residues, %d positives, failed %d"
              % (k, len(d["pred"]),
                 sum(len(x) for x in d["labels"]),
                 sum(int(np.sum(x)) for x in d["labels"]),
                 len(d["failed"])))

    all_pred = np.concatenate(preds)
    all_lab = np.concatenate(labels)
    all_w = np.concatenate(weights)
    print("\npooled: %d chains of %d listed (%d failed preprocessing)"
          % (len(all_pred), origins, failed))
    print("pooled residues: %d, positives: %d"
          % (sum(len(x) for x in all_lab),
             sum(int(np.sum(x)) for x in all_lab)))

    fig, ax = make_PR_curves([all_lab], [all_pred], [all_w],
                             ['Cross-validation'],
                             title='B-cell epitope prediction')
    legend = ax.get_legend().get_texts()[0].get_text()
    print("\nthe tool's own curve: %s" % legend)

    from sklearn.metrics import precision_recall_curve, auc
    w_rep = np.concatenate([np.ones(len(l)) * w for l, w in zip(all_lab, all_w)])
    lab_flat = np.concatenate(all_lab)
    pred_flat = np.concatenate(all_pred)
    missing = np.isnan(lab_flat) | (lab_flat < 0)
    precision, recall, _ = precision_recall_curve(
        lab_flat[~missing], pred_flat[~missing], sample_weight=w_rep[~missing])
    aucpr = auc(recall, precision)

    lo, hi = TARGET - TOL, TARGET + TOL
    print("\nAUCPR computed here: %.4f" % aucpr)
    print("AUCPR published:     %.3f" % TARGET)
    print("difference:          %+.4f" % (aucpr - TARGET))
    print("tolerance band:      [%.3f, %.3f]" % (lo, hi))
    print("VERDICT: %s" % ("PASS" if lo <= aucpr <= hi else "FAIL"))

    import json
    out = {
        "task": "B-cell epitope, five-fold cross-validation",
        "measure": "aucpr",
        "published": TARGET,
        "here": round(float(aucpr), 4),
        "tolerance": TOL,
        "lo": round(lo, 3), "hi": round(hi, 3),
        "pass": bool(lo <= aucpr <= hi),
        "legend": legend,
        "n_chains": int(len(all_pred)),
        "n_listed": int(origins),
        "n_failed": int(failed),
        "n_residues": int(sum(len(x) for x in all_lab)),
        "n_positive": int(sum(int(np.sum(x)) for x in all_lab)),
        "folds": [{"fold": k + 1, "chains": len(preds[k]),
                   "residues": int(sum(len(x) for x in labels[k])),
                   "positive": int(sum(int(np.sum(x)) for x in labels[k]))}
                  for k in range(5)],
    }
    path = os.path.join(CACHE, "scannet_bce_gate.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    print("written to %s" % path)


if __name__ == "__main__":
    main()
