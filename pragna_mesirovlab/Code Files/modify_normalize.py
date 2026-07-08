import anndata as ad
import scanpy as sc

input_raw = ad.read_h5ad("GSE158724_md-clr_test-full-fix.h5")

adata = input_raw.T

raw_adata = input_raw.raw.to_adata().T
adata.raw = raw_adata

adata.obs["timepoint"] = adata.obs["sample"].str.split("_").str[-1]
adata.obs["patient"] = adata.obs["sample"].str.split("_").str[0]

sc.pp.normalize_total(adata, target_sum=10000)
sc.pp.log1p(adata)

adata.write("modified_ssgsea_input.h5ad", compression="gzip")