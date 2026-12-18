"""Obtain three named files from the public, pinned upstream repository."""
import hashlib,sys
from pathlib import Path
from urllib.request import urlopen
from subprocess import run,PIPE
root=Path(__file__).resolve().parent
url='https://raw.githubusercontent.com/theslyprofessor/no-three-in-line-c98a/48557d072e1b41fdf676e5b7a3856cfcd0dcb4df/'
pins={
'v96_c98a_record.dat':'f1a6d53554df77e30b2fc91056174dcd0058b105259b0fb18fa77b19f2109a8c',
'patch_c98a.json':'76071215b503184ed512ef6fcecb8a8cee2a5b33522ae79211f0752ecb028d8e',
'verify_c98a.py':'ef25dc3b91439a6c47fd0a6aff1c8444b424e0774da0801da4206fb888aa5d62'
}
for name,digest in pins.items():
    f=root/name
    if f.exists():
        data=f.read_bytes()
    else:
        try:
            with urlopen(url+name,timeout=30) as r:data=r.read()
        except OSError:
            data=run(['curl','-qfsSL','--max-time','40',url+name],stdout=PIPE,check=True).stdout
    if hashlib.sha256(data).hexdigest()!=digest:
        sys.exit(name+' failed the SHA-256 check')
    if not f.exists():
        with f.open('xb') as out:out.write(data)
    print('OK',name,flush=True)
