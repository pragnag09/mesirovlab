# python script to extract full expression and metadata for jasmine enrichment scores

import h5py
import scanpy as sc
import numpy as np
import pandas as pd
import scipy.sparse as sp
import os

H5_FILE = "../GSE158724_md-clr_test-full.h5"
OUTPUT_DIR = "jasmine_results"
CELLS_PER_TIMEPOINT = 100 # use a representative sample for performance
RANDOM_SEED = 42

os.makedirs(OUTPUT_DIR, exist_ok=True)

def read_h5_col(grp, key):
    item = grp[key]
    if isinstance(item, h5py.Group):
        codes = item["codes"][:]
        cats  = item["categories"][:]
        cats  = [c.decode() if isinstance(c, bytes) else str(c) for c in cats]
        return [cats[int(c)] for c in codes]
    else:
        vals = item[:]
        return [v.decode() if isinstance(v, bytes) else str(v) for v in vals]

# metadata extraction
print("inspecting h5 file structure...")
with h5py.File(H5_FILE, "r") as f:
    # the file is transposed: genes in obs, cells in var
    cell_barcodes = read_h5_col(f["var"], "_index")
    var_data = {"cell": cell_barcodes}
    for col in f["var"].keys():
        if col == "_index": continue
        try:
            var_data[col] = read_h5_col(f["var"], col)
        except Exception:
            continue

meta_df = pd.DataFrame(var_data).set_index("cell")

# parse timepoint if missing (ex. "P11_M_AAAC..." -> M )
if "timepoint" not in meta_df.columns:
    meta_df["timepoint"] = [c.split("_")[1] if len(c.split("_")) >= 2 else "unknown"
                            for c in meta_df.index]

# load and transpose expression
print("loading expression via scanpy (then transposing)...")
adata = sc.read_h5ad(H5_FILE).T
adata.obs = meta_df

# sampling cells
np.random.seed(RANDOM_SEED)
selected = []
for arm in ["A", "B", "C"]:
    for time in ["S", "M", "E"]:
        mask = (adata.obs["arm"] == arm) & (adata.obs["timepoint"] == time)
        pool = adata.obs_names[mask].tolist()
        n    = len(pool) if CELLS_PER_TIMEPOINT is None else min(CELLS_PER_TIMEPOINT, len(pool))
        if n > 0:
            chosen = np.random.choice(pool, size=n, replace=False).tolist()
            selected.extend(chosen)

# extract full matrix (crucial for jasmine background)
sub = adata[selected, :].copy()

# handle sparse/dense data
if sp.issparse(sub.X):
    expr_df = pd.DataFrame(sub.X.toarray(), index=sub.obs_names, columns=sub.var_names).T
else:
    expr_df = pd.DataFrame(sub.X, index=sub.obs_names, columns=sub.var_names).T

# final data integrity check
if expr_df.isna().values.any():
    # fill with 0
    expr_df = expr_df.fillna(0)

# save full transcriptome for jasmine
expr_df.to_csv(f"{OUTPUT_DIR}/selected_expr.csv")
meta_out = sub.obs[["arm", "timepoint"]]
meta_out.to_csv(f"{OUTPUT_DIR}/selected_meta.csv")

print(f"complete: saved {expr_df.shape[1]} cells with full background.")