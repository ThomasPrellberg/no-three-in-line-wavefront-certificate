"""Fetch the pinned external dependencies only when missing, then verify every file."""
from pathlib import Path
from urllib.request import urlopen
from subprocess import run,PIPE
import json,hashlib,sys
root=Path(__file__).resolve().parent
T='https://raw.githubusercontent.com/theslyprofessor/no-three-in-line-c98a/48557d072e1b41fdf676e5b7a3856cfcd0dcb4df/'
A='https://raw.githubusercontent.com/Foundation-0/math0/46ddfa8134799151ed3e362c7733efcd3458a4e8/teorth_c98a/'
def get(name,url,digest):
 p=root/name
 if p.exists():
  data=p.read_bytes()
 else:
  try:
   with urlopen(url,timeout=30) as r:data=r.read()
  except OSError:
   data=run(['curl','-qfsSL','--max-time','40',url],stdout=PIPE,check=True).stdout
 if hashlib.sha256(data).hexdigest()!=digest:sys.exit('SHA-256 mismatch for '+name)
 if not p.exists():
  with p.open('xb') as f:f.write(data)
 print('OK',name,flush=True)
 return data
get('v96_c98a_record.dat',T+'v96_c98a_record.dat','f1a6d53554df77e30b2fc91056174dcd0058b105259b0fb18fa77b19f2109a8c')
get('verify_c98a.py',T+'verify_c98a.py','ef25dc3b91439a6c47fd0a6aff1c8444b424e0774da0801da4206fb888aa5d62')
src=get('certificate.json',A+'certificate.json','ba50a5bc3d51fed33601afe316f8df31f4c95ca90c167b5b94d9376153f38a01')
out=(json.dumps(json.loads(src),separators=(',',':'))+'\n').encode()
if hashlib.sha256(out).hexdigest()!='a93fb07ce05f892f1e27318dc8e3613208497881ef920a5f0f8b70e973bc8df5':sys.exit('ar.json digest mismatch')
p=root/'ar.json'
if p.exists() and p.read_bytes()!=out:sys.exit('inconsistent local ar.json')
if not p.exists():
 with p.open('xb') as f:f.write(out)
print('OK ar.json')
