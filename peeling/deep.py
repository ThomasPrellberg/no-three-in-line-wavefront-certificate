"""Run deep.cpp and verify the geometry, exact mass, lines and exterior."""
from fractions import Fraction as Q
import sys,subprocess,hashlib,json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
home=Path(__file__).resolve().parent
def need(x,msg):
 if not x:raise ValueError(msg)
def file(name,digest):
 p=home/name
 need(hashlib.sha256(p.read_bytes()).hexdigest()==digest,name)
 return p
def upper(x,n=16):
 a=-(-x*10**n//1)
 return str(a//10**n)+'.'+str(a%10**n).zfill(n)
sys.path.insert(0,str(file('verify_c98a.py','ef25dc3b91439a6c47fd0a6aff1c8444b424e0774da0801da4206fb888aa5d62').parent))
import verify_c98a as v
tab=file('v96_c98a_record.dat','f1a6d53554df77e30b2fc91056174dcd0058b105259b0fb18fa77b19f2109a8c')
H=v.load_table(tab)
ar=json.loads(file('ar.json','a93fb07ce05f892f1e27318dc8e3613208497881ef920a5f0f8b70e973bc8df5').read_text())
def run(src='trim.json',workers='3'):
 workers=int(workers); need(1<=workers<=16,'workers')
 d=json.loads((home/src).read_text());g=d['groups'];T=d['orientation']
 need(d['G']==32 and len(T)==len(g)==107 and all(type(o)==int and 0<=o<4 for o in T),'format')
 need(all(len(r)==5 and all(type(u)==int for u in r) for r in g),'groups')
 need(sorted(r[:4] for r in g)==sorted(r[:4] for r in ar['groups']),'support')
 need(v.validate_patch_structure(32,[r[:4]+[1] for r in g])==194,'multiplicities')
 pi,_=v.machin_pi_bounds();s=v.S_SCALE
 _,E=v.verify_exterior(pi,s)
 thresh=int((2**102)*pi*pi/(3*s*s))
 data=[thresh]+[z for row in H for z in row]+[len(g)]
 old={tuple(r[:4]):(k,o) for k,(r,o) in enumerate(zip(ar['groups'],ar['orientation']))}
 win=json.loads(file('win.json','ad726619c2388b15a5ae860f4e7d716def81d81350add5e9656daec7753145a4').read_text())
 drop=[k for k,(i,j,a,b,e) in enumerate(win['groups']) if H[i][j]*100000073+10**8*e <10**8]
 need(T==win['orientation'] and [r[:4] for r in g]==[r[:4] for r in win['groups']], 'order or directions')
 holes=d['zero']
 need(holes==drop and len(holes)==32,'omitted groups')
 changed=timechanged=W=0;low=10**15
 for k,((i,j,a,b,e),o) in enumerate(zip(g,T)):
  r=H[i][j]*100000073
  h=r+10**8*e;need(0<h<10**14,'height')
  if k in holes:
   need(e==-H[i][j],'zero placeholder')
   h=0
  oldk,oldo=old[i,j,a,b];changed+=k!=oldk;timechanged+=oldo!=o
  data.extend([32*i+a,32*j+b,o,h,r])
  W+=Q(h-r,10**8)*(1+int((i,a)!=(j,b)))
  low=min(low,h)
 M=s*(v.LAM*Q(sum(map(sum,H)),96**2*10**5)+Q(W,3072**2*10**5))
 need(M==Q(1644291124656293875561080348223251,1048576000000000000000000000000000),'mass')
 print(len(holes),'zero groups',sum(1+(g[k][0:3:2]!=g[k][1:4:2]) for k in holes),'omitted squares')
 print('change from win',float(M-Q(321150533812583348661398191557,204800000000000000000000000000)))
 print(src,'changed positions',changed,'changed clocks',timechanged,'signed decreases',sum(a[-1]<0 for a in g),'minimum unscaled height',Q(low,10**13))
 print('excess',W,'mass',M,v.fmt_frac(M,19),'gain over #1137',v.fmt_frac(M-Q(160575086273911499361104291091,102400000000000000000000000000),19),flush=True)
 def batch(k):
  z=subprocess.run([str(home/'deep'),str(k),str(workers)],input=' '.join(map(str,data))+'\n',text=True,stdout=subprocess.PIPE,check=True)
  return [list(map(int,row.split())) for row in z.stdout.splitlines()]
 with ThreadPoolExecutor(max_workers=workers) as pool:
  fut=[pool.submit(batch,k) for k in range(workers)]
  _,_,_,_,A=v.check_line_loads(H,g,s)
  print('line <=',upper(A*s),'exterior <=',upper(E,19),flush=True)
  values=sorted(t for f in fut for t in f.result())
 need([a[0] for a in values]==[k for k in range(107) if k not in holes],'incomplete')
 need(all(4*l==3*n+1 and 1<=D<=8192 and 0<r<=thresh for k,n,l,D,r in values),'box bound')
 R,k=max((Q(3*r,2**102)*s*s/(pi*pi),k) for k,n,l,D,r in values)
 print('tested',sum(v[1] for v in values),'accepted',sum(v[2] for v in values),'max denominator',max(v[3] for v in values))
 print('patch <=',upper(R,19),'group',k)
 need(R<1 and E<1 and A*s<2,'final inequalities')
 print('PASS')
if __name__=='__main__':run(*sys.argv[1:])
