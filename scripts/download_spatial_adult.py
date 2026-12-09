from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import urllib.request,json,hashlib,time
R=Path(__file__).resolve().parent.parent;D=R/'data'/'spatial'/'GSE267315';D.mkdir(parents=True,exist_ok=True)
jobs=[('GSM8263824',32),('GSM8263825',34)]
def f(z):
 gsm,age=z;name=f'{gsm}_scStereo_age{age}.tissue.gef';url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8263nnn/{gsm}/suppl/{name}';p=D/name;t=time.time()
 try:
  if not p.exists():
   with urllib.request.urlopen(url,timeout=120) as q,open(str(p)+'.part','wb') as out:
    while True:
     b=q.read(4*1024*1024)
     if not b:break
     out.write(b)
   Path(str(p)+'.part').rename(p)
  h=hashlib.sha256()
  with p.open('rb') as q:
   for b in iter(lambda:q.read(4*1024*1024),b''):h.update(b)
  r={'url':url,'path':str(p),'status':'downloaded_or_existing','bytes':p.stat().st_size,'sha256':h.hexdigest(),'elapsed_seconds':round(time.time()-t,2)}
 except Exception as e:r={'url':url,'status':'error','error':str(e)}
 print(r,flush=True);return r
with ThreadPoolExecutor(max_workers=2) as ex:log=list(ex.map(f,jobs))
(R/'evidence'/'adult_spatial_download_manifest.json').write_text(json.dumps(log,indent=2))
