import anndata as ad

input_raw = ad.read_h5ad('GSE158724_md-clr_test-full-fix.h5')
adata = input_raw.T

raw_adata = input_raw.raw.to_adata().T
adata.raw = raw_adata

adata.obs['timepoint'] = adata.obs['sample'].str.split('_').str[-1]
adata.obs['patient'] = adata.obs['sample'].str.split('_').str[0]

'''if adata.raw.to_adata().X is None:
    print("None")
else:
    print("Not none")
    print(adata.obs.columns)
    print(adata.raw.to_adata().X[:10, :])'''
    
adata.write('modified.h5ad')