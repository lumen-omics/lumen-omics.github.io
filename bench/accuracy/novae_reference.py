# reference embeddings from the original package: novae_ref.py in.h5ad model out.h5ad visium|xy
import sys,time,numpy as np,anndata as ad,novae,torch,warnings; warnings.filterwarnings('ignore')
src,model,out,kind=sys.argv[1:5]; a=ad.read_h5ad(src); raw=a.layers['counts'] if 'counts' in a.layers else a.X
b=ad.AnnData(raw.astype('f4').copy() if hasattr(raw,'tocsr') else np.asarray(raw,'f4'),obs=a.obs[[]].copy(),var=a.var[[c for c in a.var if c=='highly_variable']].copy()); b.obsm['spatial']=np.asarray(a.obsm['spatial'],'f8')[:,:2]
if len(sys.argv)>5: b.obsm['spatial']*=float(sys.argv[5])
b.var_names_make_unique()
if kind=='visium': novae.spatial_neighbors(b,technology='visium')
else: novae.spatial_neighbors(b,radius=float(sys.argv[6]) if len(sys.argv)>6 else 80)
m=novae.Novae.from_pretrained(f"{__import__('os').environ.get('NOVAE','.')}/novae-{model}"); m.mode.trained=True
t=time.time(); m.compute_representations(b); print('seconds',time.time()-t, 'genes',int(b.var['novae_use_gene'].sum()) if 'novae_use_gene' in b.var else b.var.columns.tolist()); print(b)
m.assign_domains(b,level=7); print(b.obs.iloc[:, -1].value_counts().head(8)); b.write_h5ad(out)
