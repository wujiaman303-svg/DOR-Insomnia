from pathlib import Path
import csv, json, urllib.request, urllib.parse, hashlib, time
from concurrent.futures import ThreadPoolExecutor
R=Path(__file__).resolve().parent.parent
D=R/'data/ppi_gc';D.mkdir(parents=True,exist_ok=True)
genes=[x['gene'] for x in csv.DictReader((R/'tables/shared_GC_insomnia.tsv').open(),delimiter='\t')]
common={'identifiers':'\r'.join(genes),'species':9606,'caller_identity':'DOR-insomnia-public-data-reanalysis'}
jobs=[('get_string_ids','string_mapping.tsv',{'limit':1,'echo_query':1}),
 ('network','string_network.tsv',{'required_score':700,'add_nodes':0,'network_type':'functional'}),
 ('network','string_physical_network.tsv',{'required_score':700,'add_nodes':0,'network_type':'physical'}),
 ('enrichment','string_enrichment.tsv',{})]
def fetch(j):
 endpoint,name,extra=j;url='https://string-db.org/api/tsv/'+endpoint
 payload={**common,**extra}; data=urllib.parse.urlencode(payload).encode()
 try:
  req=urllib.request.Request(url,data=data,headers={'User-Agent':'reproducible research data retrieval'})
  raw=urllib.request.urlopen(req,timeout=120).read();(D/name).write_bytes(raw)
  return {'url':url,'parameters':payload,'file':name,'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest(),'status':'ok'}
 except Exception as e:return {'url':url,'parameters':payload,'status':'error','error':str(e)}
with ThreadPoolExecutor(max_workers=2) as ex:log=list(ex.map(fetch,jobs))
(R/'evidence/string_gc_download_manifest.json').write_text(json.dumps({'analysis':'Granulosa DOR-insomnia cross-cohort association; blood shared0 remains separate','gene_source':'tables/shared_GC_insomnia.tsv','enrichment_background':'STRING default proteome, not common tested universe','retrieval_date':'2026-12-07','requests':log},indent=2))
for x in log:print(x['file'] if 'file'in x else x['url'],x['status'],x.get('bytes',x.get('error')))
