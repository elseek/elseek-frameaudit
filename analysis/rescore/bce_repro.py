
import os, sys, pickle
import numpy as np, pandas as pd

S = os.environ["SCANNET_DIR"]
sys.path.insert(0, S)
os.chdir(S)

import preprocessing.pipelines as pipelines
import utilities.dataset_utils as dataset_utils
import utilities.wrappers as wrappers
import utilities.paths as paths

fold = int(sys.argv[1])
out = sys.argv[2]
stage = sys.argv[3] if len(sys.argv) > 3 else "all"

Lmax_aa = 2120
pipeline = pipelines.ScanNetPipeline(with_atom=True, aa_features="sequence")

origins, seqs, resids, labels = dataset_utils.read_labels(
    "datasets/BCE/labels_fold%d.txt" % fold)
print("fold %d: %d chains" % (fold, len(origins)), flush=True)

inputs, outputs, failed = pipeline.build_processed_dataset(
    "BCE_fold%d" % fold,
    list_origins=origins, list_resids=resids, list_labels=labels,
    biounit=False, save=True, fresh=False, permissive=True, ncores=2)
print("preprocessed; failed:", len(failed), flush=True)
if stage == "preprocess":
    sys.exit(0)

table = pd.read_csv("datasets/BCE/table.csv", sep=",")
w = np.array(table["Sample weight"][table["Set"] == "Fold %d" % fold])
w = np.array([w[b] for b in range(len(w)) if b not in failed])

model = wrappers.load_model(paths.model_folder + "ScanNet_PAI_noMSA_%d" % (fold - 1),
                            Lmax=Lmax_aa)
pred = model.predict(inputs, return_all=False, batch_size=1)
lab = np.array([np.argmax(l, axis=1)[:Lmax_aa] for l in outputs])

pickle.dump({"pred": pred, "labels": lab, "weights": w,
             "failed": failed, "n_origins": len(origins)},
            open(out, "wb"))
print("saved", out, flush=True)
