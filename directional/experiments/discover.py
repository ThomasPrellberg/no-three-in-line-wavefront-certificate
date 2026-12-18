"""Optional numerical search for the 107 patch excesses and their directions.
Requires Python with NumPy and SciPy. Build the auxiliary library first:
    c++ -std=c++17 -O3 -fPIC -shared stripe.cpp -o stripe.so
On macOS use -dynamiclib in place of -shared.
Writes search-candidate.json in the working directory. This is a heuristic.
Run the independent exact checker on any proposed witness.
"""
import sys
import json, time, ctypes as ct, os
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
here=Path(__file__).resolve().parent
inputs=here if (here/'verify_c98a.py').is_file() else here.parent
sys.path.insert(0,str(inputs))
import verify_c98a as V
from fractions import Fraction as Q
h=V.load_table(inputs/'v96_c98a_record.dat')
tab=np.array(h,dtype=float)/1e5
G,groups=V.load_patch(inputs/'patch_c98a.json')
loc=np.ascontiguousarray([t[:4] for t in groups],dtype=np.int32)
h0=np.array([t[4] for t in groups])/1e5
lib=ct.CDLL(str(here/'stripe.so'))
lib.run98.restype=None
def call(x,q,loc=loc,G=G):
 x=np.ascontiguousarray(x,dtype=np.float64)
 q=np.ascontiguousarray(q,dtype=np.float64)
 y=np.empty((len(q),len(x)+1))
 p=lambda a:ct.c_void_p(a.ctypes.data)
 lib.run98(G,len(x),p(loc),p(x),len(q),p(q),p(y),p(tab))
 return y
def pos(loc=loc,G=G):return G*loc[:,:2]+loc[:,2:]
def count(loc=loc):return 1.+(pos(loc)[:,0]!=pos(loc)[:,1])
def mass(x,loc=loc,G=G):
 e=count(loc)@x
 return (float(V.LAM)*1445165795/921600000+e/(G*96)**2)*float(V.S_SCALE)
# Codes 0,1,2,3 stand for decreasing x, increasing x,
# decreasing y, increasing y on the representative. In the C++ kernel a
# phase encodes this choice and a strip thickness in eighths of a side.
def code(k,t,i,j,d):
 h=(i,d-1-i,j,d-1-j)[t]
 return 32*k+8*t+h*(8//d)
P=pos()
# Corner pilot: allow the first or last eighth of the square on the near
# edge. At the far edge the whole square must be counted.
def q0(orient,ks=range(len(P))):
 return [(code(k,t,7*i,7*j,8),x+i,y+j,x+i,y+j) for k in ks for x,y in [P[k]] for t in (range(4) if orient is None else [orient[k]]) for i in (0,1) for j in (0,1)]
def boxes(B,T):
 return [(code(k,T[k],i,j,d),x+(i+r)/d,y+(j+s)/d,x+(i+.5)/d,y+(j+.5)/d) for k,i,j,d in B for x,y in [P[k]] for r in range(2) for s in range(2)]
# Add adaptive cuts only from smallest failing boxes. The final check is
# independent of the float estimate here.
def tree(x,T,m):
 B=[(k,i,j,2) for k in range(len(x)) for i in range(2) for j in range(2)]
 count=0; worst=0;bad=[];qbad=[]
 while B:
  b=sorted(B,key=lambda a:code(a[0],T[a[0]],*a[1:]))
  q=boxes(b,T)
  Y=call(x,q)[:,0].reshape(-1,4).max(axis=1)
  count+=len(B);B=[]
  for idx,(z,v) in enumerate(zip(b,Y)):
   k,i,j,d=z
   if v>1-m:
    if d<8:
     B.extend([(k,2*i+r,2*j+s,2*d) for r in (0,1) for s in (0,1)])
     continue
    bad.append(z);qbad.extend(q[4*idx:4*idx+4])
   worst=max(worst,v)
 return bad,qbad,count,worst
def save(x,T):
 y=dict(G=G,groups=[[int(z) for z in g[:4]]+[max(1,round(v*1e5))] for v,g in zip(x,groups)],orientation=[int(z) for z in T])
 json.dump(y,open('search-candidate.json','w'))
# At a fixed point the risk is a convex quadratic of the heights.
# Iteratively linearise at the incumbent and maximise the weighted sum.
def cut(x,T,m=4e-6):
 A=[];B=[];q=q0(T)
 for it in range(15):
  t0=time.time(); Y=call(x,sorted(q))
  A.append(Y[:,1:]);B.append(1-m-Y[:,0]+Y[:,1:]@x)
  r=linprog(-count(),np.vstack(A)*1e5,np.concatenate(B)*1e5,bounds=(.0001,4.),method='highs')
  if not r.success:print(r.message); break
  x=np.floor(1e5*r.x+.000001)/1e5
  print('LP',it,mass(x),'max h',x.max(),'zero',sum(x<.0002),flush=True)
  bad,q,c,w=tree(x,T,m*.57)
  save(x,T)
  print('bad',len(bad),'max',w,'boxes',c,'elapsed',time.time()-t0,flush=True)
  if not bad:break
 return x
if __name__=='__main__':
 Y=call(h0,q0(None))
 risk=Y[:,0].reshape(-1,4,4).max(axis=2)
 T=risk.argmin(axis=1)
 print(risk.min(axis=1).max(),T,flush=True)
 rand=np.random.default_rng(13).uniform(-.01,.01,len(h0));print('deriv error',np.max(np.abs((call(h0+rand,q0(T))[:,0]-call(h0-rand,q0(T))[:,0])/2-call(h0,q0(T))[:,1:]@rand)),flush=True)
 x=cut(h0,T)
