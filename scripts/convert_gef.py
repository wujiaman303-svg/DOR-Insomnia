"""Lossless aggregation of all gene/bin1 counts into fixed non-overlapping bin50.
No plots. Each raw bin1 molecule count is retained in one spatial bin.
"""
from pathlib import Path
import h5py,numpy as np,scipy.sparse as sp,scipy.io as sio,gzip,json,time
R=Path(__file__).resolve().parent.parent
for p in sorted((R/'data/spatial/GSE267315').glob('*.gef')):
 t=time.time();o=p.parent/p.stem;o.mkdir(exist_ok=True)
 if (o/'conversion_summary.json').exists():continue
 with h5py.File(p,'r') as f:
  ds=f['geneExp/bin1/expression'];gg=f['geneExp/bin1/gene'][:]
  resolution=int(ds.attrs['resolution'][0]);bin_size=50
  # Fixed bin IDs over the entire chip; no cell or gene subsampling.
  ny=int(ds.attrs['maxY'][0])//bin_size+1
  rr=[];cc=[];vv=[];total=0
  for k,g in enumerate(gg):
   a=ds[int(g['offset']):int(g['offset'])+int(g['count'])]
   key=(a['x'].astype(np.int64)//bin_size)*ny+(a['y'].astype(np.int64)//bin_size)
   uniq,inv=np.unique(key,return_inverse=True)
   val=np.bincount(inv,weights=a['count'].astype(np.float64)).astype(np.int32)
   rr.append(np.full(len(uniq),k,dtype=np.int32));cc.append(uniq.astype(np.int32));vv.append(val);total+=int(val.sum())
   if k%5000==0:print(p.name,k,'/',len(gg),flush=True)
  r=np.concatenate(rr);c=np.concatenate(cc);v=np.concatenate(vv)
  keys=np.unique(c);c=np.searchsorted(keys,c)
  mat=sp.coo_matrix((v,(r,c)),shape=(len(gg),len(keys))).tocsc()
  assert int(mat.sum())==total
  with gzip.open(o/'counts.mtx.gz','wb',compresslevel=3) as out:sio.mmwrite(out,mat)
  names=[g['gene'].decode() for g in gg]
  with gzip.open(o/'features.tsv.gz','wt') as out:
   out.writelines(f'{n}\t{n}\tGene Expression\n' for n in names)
  with gzip.open(o/'barcodes.tsv.gz','wt') as out:out.writelines(f'bin50_{int(k)}\n' for k in keys)
  totals=np.asarray(mat.sum(axis=0)).ravel();ng=np.diff(mat.indptr)
  with gzip.open(o/'positions.tsv.gz','wt') as out:
   out.write('barcode\tx_bin\ty_bin\tx_um\ty_um\ttotal_counts\tn_genes\n')
   for k,n,genes in zip(keys,totals,ng):
    x=int(k)//ny;y=int(k)%ny
    out.write(f'bin50_{int(k)}\t{x}\t{y}\t{(x+.5)*bin_size*resolution/1000}\t{(y+.5)*bin_size*resolution/1000}\t{int(n)}\t{genes}\n')
  summary={'source':p.name,'all_genes':len(names),'all_nonzero_bins':len(keys),'total_UMI':total,'bin_size':bin_size,'resolution_nm':resolution,'bin_width_um':bin_size*resolution/1000,'coordinate_transform':'native chip x/y; bin centers; no H&E image registration','raw_records':len(ds),'seconds':round(time.time()-t,2)}
  (o/'conversion_summary.json').write_text(json.dumps(summary,indent=2));print(summary,flush=True)
