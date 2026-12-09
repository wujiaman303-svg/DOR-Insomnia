"""Retrieve the frozen public processed inputs, not controlled FASTQ data.
Run from any directory: python3 scripts/download_core_data.py
Existing files are verified against the delivered SHA256 manifest.
"""
from pathlib import Path
import csv,urllib.request,hashlib,json
R=Path(__file__).resolve().parent.parent
manifest=R/'data_download_manifest.tsv'
rows=list(csv.DictReader(manifest.open(),delimiter='\t'))
for row in rows:
 p=R/row['relative_path'];p.parent.mkdir(parents=True,exist_ok=True)
 if not p.exists():
  temp=Path(str(p)+'.part')
  with urllib.request.urlopen(row['url'],timeout=180) as src,temp.open('wb') as dst:
   for chunk in iter(lambda:src.read(4*1024*1024),b''):dst.write(chunk)
  temp.rename(p)
 h=hashlib.sha256()
 with p.open('rb') as src:
  for chunk in iter(lambda:src.read(4*1024*1024),b''):h.update(chunk)
 if h.hexdigest()!=row['sha256']:raise RuntimeError('SHA256 mismatch: '+str(p))
 print('verified',row['relative_path'],flush=True)
# Freeze the same official HGNC Ensembl map consumed by the R models.
hgnc=R/'data/bulk/hgnc_complete_set.txt'
genes=list(csv.DictReader(hgnc.open(),delimiter='\t'))
with (hgnc.parent/'ensembl_hgnc_verified.tsv').open('w') as out:
 for gene in genes:
  if gene['status']=='Approved' and gene['ensembl_gene_id']:
   out.write(gene['ensembl_gene_id']+'\t'+gene['symbol']+'\n')
print('Prepared HGNC mapping. Convert spatial GEF files with convert_gef.py before R analysis.')
