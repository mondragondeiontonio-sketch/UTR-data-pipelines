"""Pinned official measurement and oligo acquisition; no upstream code execution."""
import os,sys,json,urllib.request,hashlib,shutil,datetime,subprocess
from pathlib import Path
W=Path(os.environ['SABETI_WORKSPACE']).resolve();HERE=Path(__file__).resolve().parent;R=HERE.parents[1];S=W/'data/Sabeti';receipt=[]
for a in json.loads((HERE/'sources.json').read_text()):
 p=S/a['relative'];p.parent.mkdir(parents=True,exist_ok=True)
 if os.environ.get('SABETI_OFFLINE')=='1':
  shutil.copyfile(R/'resources/sabeti_public_cache'/a['filename'],p);code=None
 else:
  print('request',a['url'],flush=True)
  ret=subprocess.run(['curl','--fail','--location','--silent','--show-error','--proto','=https','--proto-redir','=https','--retry','2','--retry-delay','15','--connect-timeout','20','--max-time','120','--user-agent','Mozilla/5.0 (X11; Linux x86_64)','--output',str(p),'--write-out','%{http_code}',a['url']],capture_output=True,text=True)
  if ret.returncode:raise RuntimeError('public download failed: '+ret.stderr)
  code=int(ret.stdout)
 assert p.stat().st_size==a['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==a['sha256'],'source checksum mismatch'
 receipt.append(dict(source=a['url'],sha256=a['sha256'],HTTP=code,acquisition='BUNDLED_PUBLIC_SOURCE_CACHE' if code is None else 'FRESH_PUBLIC_NETWORK'));print('downloaded',a['filename'],flush=True)
p=S/'rawdata_and_cache/pmirGLO_construct.txt';p.parent.mkdir(exist_ok=True);shutil.copyfile(R/'resources/sabeti_context/pmirGLO_construct.txt',p)
(W/'DOWNLOAD_RECEIPT.json').write_text(json.dumps(receipt,indent=2)+'\n')

for name in ['fastUTR_mpra.txt','FJ376737.gb','U55763.gb']:
 target=S/'rawdata_and_cache'/name if name=='fastUTR_mpra.txt' else S/'source_closure'/name
 shutil.copyfile(R/'resources/sabeti_public_cache'/name,target)
