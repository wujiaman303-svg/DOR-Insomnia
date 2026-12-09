from pathlib import Path
import urllib.request,urllib.parse,csv,io,json,time
from concurrent.futures import ThreadPoolExecutor
R=Path(__file__).resolve().parent.parent;D=R/'data/ppi_gc'
background=(R/'tables/common_GC_insomnia_background.txt').read_text().splitlines()
genes=[x['gene'] for x in csv.DictReader((R/'tables/shared_GC_insomnia.tsv').open(),delimiter='\t')]
base='https://version-12-5.string-db.org/api/tsv/'
def req(endpoint,params):
 q=urllib.request.Request(base+endpoint,data=urllib.parse.urlencode(params).encode())
 return urllib.request.urlopen(q,timeout=120).read().decode()
def batch(start):
 bg=background[start:start+500]
 text=req('get_string_ids',{'identifiers':'\r'.join(bg),'species':9606,'limit':1,'echo_query':1,'caller_identity':'DOR-insomnia-reanalysis'})
 rows=list(csv.DictReader(io.StringIO(text),delimiter='\t'));print('mapped batch',start,len(rows),flush=True);return rows
with ThreadPoolExecutor(max_workers=2) as p:parts=list(p.map(batch,range(0,len(background),500)))
rows=[row for part in parts for row in part]
keys=list(rows[0])
with (D/'common_background_mapping.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=keys,delimiter='\t');w.writeheader();w.writerows(rows)
ids=sorted({x['stringId'] for x in rows})
raw=req('enrichment',{'identifiers':'\r'.join(genes),'species':9606,'background_string_identifiers':'\r'.join(ids),'caller_identity':'DOR-insomnia-reanalysis'})
old=D/'string_enrichment.tsv'
if old.exists():(D/'string_enrichment_default_proteome.tsv').write_bytes(old.read_bytes())
old.write_text(raw)
manifest={'source':'STRING12.5','input_background_genes':len(background),'mapped_unique_STRING_ids':len(ids),'query_gene_count':len(genes),'background':'common testable approved genes in granulosa DOR and insomnia; STRING-mappable subset','mapping_endpoint':base+'get_string_ids','enrichment_endpoint':base+'enrichment','retrieved':'2026-12-07'}
(R/'evidence/string_gc_background_manifest.json').write_text(json.dumps(manifest,indent=2));print(manifest,flush=True)
