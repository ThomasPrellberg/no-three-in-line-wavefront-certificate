"""Optional numerical search. Uses NumPy, SciPy and a compiled true.so.
Only candidate weights enter the separate integer checker proof.py.
Always run from this directory. Use --signed for the second certificate.
"""
import numpy as np
import ctypes as ct
from scipy.optimize import linprog
import json, time
from pathlib import Path
D=8192
import sys
signed="--signed" in sys.argv
data=json.load(open('../win.json')); rows=data['groups']
loc=np.ascontiguousarray([t[:4] for t in rows],dtype=np.int32)
P=32*loc[:,:2]+loc[:,2:]
orient=data['orientation']
tab=np.ascontiguousarray(np.array(list(map(int,Path('../v96_c98a_record.dat').read_text().split()))[1:1+96**2]).reshape(96,96)/1e5)
wt=1.+(P[:,0]!=P[:,1]);old=np.array([r[4] for r in rows])/1e5
base=1.00000073*tab[loc[:,0],loc[:,1]]
dead=(base+old<1e-5)
assert sum(dead)==32
old[dead]=-base[dead]
lib=ct.CDLL('./true.so')
lib.run98.restype=None
def call(x,samples):
 def query(k,a,b):
  t=orient[k];z=(a,D-a,b,D-b)[t]
  x,y=P[k]+np.array([a,b])/D
  return (k*4+t)*(D+1)+z,x,y,x,y
 x=np.ascontiguousarray(x,dtype=np.float64)
 q=np.ascontiguousarray([query(*s) for s in samples],dtype=np.float64)
 y=np.empty((len(q),len(x)+1))
 p=lambda a:ct.c_void_p(a.ctypes.data)
 lib.run98(32,len(x),p(loc),p(x),len(q),p(q),p(y),p(tab))
 return y
def mass(x):return (1.00000073*1445165795/921600000+x/3072**2)*1.00000000942659
def lp(x,samp,Y):
 A=Y[:,1:];b=1.-Y[:,0]+A@x
 r=linprog(-wt,A*1e5,b*1e5,bounds=[(-float(u),-float(u) if zero else None) for u,zero in zip(base,dead)] if signed else (0,None),method='highs')
 if not r.success:raise RuntimeError(r.message)
 z=-r.ineqlin.marginals*1e5
 keep=[(int(k),int(u),int(v),round(float(w)*1e10)) for (k,u,v),w in zip(samp,z) if w>1e-8]
 print("LP",len(samp),len(keep),-r.fun,mass(-r.fun),'gain',mass(-r.fun)-mass(wt@old),'min',np.min(z@A/wt),'last',r.x[-5:],'max',r.x.max(),flush=True)
 Path('candidate-zero.json' if signed else 'candidate-nonnegative.json').write_text(json.dumps(dict(den=D,samples=keep,ref=np.maximum(np.round(x*1e10),np.array([-(round(tab[i,j]*1e5)*100000073//1000) for i,j,a,b in loc]) if signed else 0).astype(np.int64).tolist())))
 Path('zero-candidate.json' if signed else 'nonnegative-candidate.json').write_text(json.dumps(dict(G=32,groups=[r[:4]+[round(float(xx)*1e5)] for r,xx in zip(rows,r.x)],orientation=orient)))
 return r,keep
def grid(d):return [(k,i*D//d,j*D//d) for k in range(len(P)) if not dead[k] for i in range(d+1) for j in range(d+1)]
if __name__=='__main__':
 x=old.copy()
 samp=grid(4);Y=call(x,samp);r,keep=lp(x,samp,Y)
 print("risk",Y[:,0].max())
 for d in [8,16,32,64,128,256]:
  h=D//d
  extra={(k,u+i,v+j) for k,u,v,z in keep for i in [-h,0,h] for j in [-h,0,h] if 0<=u+i<=D and 0<=v+j<=D}
  sample2=sorted(set(samp)|extra)
  y=call(x,sample2)
  r,keep=lp(x,sample2,y)
  samp=sorted(set(grid(1))|set(k[:3] for k in keep)|extra)
  xnew=r.x
  if d in [8,32,128,256]:
   x=xnew
   samp=sorted(set(grid(4))|set(samp))
   y=call(x,samp)
   r,keep=lp(x,samp,y)
