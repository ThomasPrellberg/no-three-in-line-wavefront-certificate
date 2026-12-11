"""Run in the directory containing release.cpp, h.in, t.in and lines.py."""
import os,sys,subprocess,concurrent.futures,argparse
from pathlib import Path
from hashlib import sha256
from lines import H, M
if not __debug__:raise RuntimeError('Run without -O')
assert sha256(Path('release.cpp').read_bytes()).hexdigest()=='0b8471ab169d45dd855dd50bd9b304276c5a59958dbdfe68eb4f0559bf043771'
D=65536
cells=[(i,j) for i in range(40) for j in range(i,40) if H[i][j]]
assert len(cells)==802
def parse(p,line):
 i,j=p
 vs=line.split()
 x,y,d,a,u=map(int,vs[:5])
 assert (x,y,d)==(D*i,D*j,D) and (a,u)==(D*D,0)
 calls=1;size=D;accepted=work=leaves=0
 for item in vs[6:]:
  n,b=map(int,item.split('/'))
  assert calls==n>0 and 0<=b<=n and size>=2
  accepted+=size*size*b;work+=n;leaves+=b
  calls=4*(n-b);size//=2
 assert accepted==a and not calls and 3*work+1==4*leaves
 return work,leaves,len(vs)-7
def path(p):return Path('results')/('%02d-%02d.txt'%p)
def one(p):
 f=path(p)
 if f.exists():parse(p,f.read_text());return
 cmd=['./release',str(D*p[0]),str(D*p[1]),str(D)]
 r=subprocess.run(cmd,check=True,text=True,capture_output=True)
 assert not r.stderr.strip()
 parse(p,r.stdout)
 tmp=f.with_suffix('.tmp'+str(os.getpid()))
 tmp.write_text(r.stdout);os.replace(tmp,f)
 print('checked',p,flush=True)
def report(saved):
 if saved:
  print('Checking supplied log only. This does not recompute the geometry.')
  lines=Path('certificate.txt').read_text().splitlines()
  assert len(lines)==len(cells)
  jobs=list(zip(cells,lines))
 else:jobs=[(p,path(p).read_text())for p in cells if path(p).exists()]
 if not jobs:print('No completed jobs.');return
 work,leaves,depth=zip(*(parse(p,s)for p,s in jobs))
 print(len(jobs),'of',len(cells),'jobs,',sum(work),'boxes,',sum(leaves),'accepted leaves, depth',max(depth))
 if len(jobs)==len(cells):
  print('All positive cells accounted for. Mass',M)
  if not saved:
   print('ANGULAR PASS. Ordered-sweep coefficient exceeds 1.56010135.')
   Path('replayed.txt').write_text(''.join(s.strip()+'\n' for p,s in jobs))
   if Path('certificate.txt').exists():
    def ints(s):
     v=s.split()
     return v[:5]+v[6:]
    old=Path('certificate.txt').read_text().splitlines()
    assert list(map(ints,old))==[ints(s) for p,s in jobs]
    print('All per-depth counts agree with certificate.txt.')
 else:print('INCOMPLETE')
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('--jobs',type=int,default=1)
 p.add_argument('--shard',type=int,default=0)
 p.add_argument('--count',type=int,default=1)
 p.add_argument('--report',action='store_true')
 p.add_argument('--archive',action='store_true')
 a=p.parse_args();assert 0<=a.shard<a.count and a.jobs>0
 if not (a.report or a.archive):
  Path('results').mkdir(exist_ok=True)
  with concurrent.futures.ThreadPoolExecutor(max_workers=a.jobs) as pool:
   list(pool.map(one,cells[a.shard::a.count]))
 report(a.archive)
