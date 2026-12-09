from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import urllib.request,urllib.parse,json,re,hashlib,time
root=Path(__file__).resolve().parent.parent;E=root/'evidence';jobs=[]
def add(url,path):jobs.append((url,path))
s=(E/'GSE260685_family.soft').read_text()
for block in s.split('^SAMPLE = ')[1:]:
 gsm=block.splitlines()[0]
 for l in block.splitlines():
  if l.startswith('!Sample_supplementary_file'):
   url=l.split(' = ',1)[1].replace('ftp://','https://');add(url,root/'data'/'single_cell'/'GSE260685'/url.rsplit('/',1)[1])
for acc in ['GSE274832','GSE193136','GSE232306','GSE286918']:
 for l in (E/(acc+'_family.soft')).read_text().splitlines():
  if l.startswith('!Series_supplementary_file'):
   url=l.split(' = ',1)[1].replace('ftp://','https://');add(url,root/'data'/'bulk'/url.rsplit('/',1)[1])
add('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE208nnn/GSE208668/matrix/GSE208668_series_matrix.txt.gz',root/'data'/'bulk'/'GSE208668_series_matrix.txt.gz')
add('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL10904&targ=self&form=text&view=full',E/'GPL10904.soft')
for pmc in ['PMC11031396','PMC12740089']:
 add('https://www.ebi.ac.uk/europepmc/webservices/rest/'+pmc+'/fullTextXML',E/(pmc+'_fulltext.xml'))
for acc in ['GSE267315']:
 add('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?'+urllib.parse.urlencode({'acc':acc,'targ':'all','form':'text','view':'full'}),E/(acc+'_family.soft'))
log=[]
def f(job):
 url,p=job;p.parent.mkdir(parents=True,exist_ok=True);t=time.time()
 try:
  if p.exists() and p.stat().st_size>0:data=p.read_bytes();status='existing'
  else:
   q=urllib.request.Request(url,headers={'User-Agent':'DOR insomnia research reproducible public-data download'})
   data=urllib.request.urlopen(q,timeout=120).read();p.write_bytes(data);status='downloaded'
  z={'url':url,'path':str(p),'status':status,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'elapsed_seconds':round(time.time()-t,2)}
 except Exception as x:z={'url':url,'path':str(p),'status':'error','error':str(x),'elapsed_seconds':round(time.time()-t,2)}
 print(z,flush=True);return z
with ThreadPoolExecutor(max_workers=4) as ex:log=list(ex.map(f,jobs))
(E/'primary_download_manifest.json').write_text(json.dumps(log,indent=2,ensure_ascii=False))
