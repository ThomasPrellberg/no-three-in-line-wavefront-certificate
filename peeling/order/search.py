"""Choose a group order and directional clocks. Numerical search only.
Run from this directory after building slopes.so as described in README.md.
"""
import ctypes as c
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

j=json.loads(Path('../ar.json').read_text())
h=np.array(j['groups'],np.int32)
xv=np.ascontiguousarray(h[:,:4])
D=h[:,:2]*32+h[:,2:4]
tab=np.loadtxt('../v96_c98a_record.dat',max_rows=96,skiprows=1)/1e5
lam=1.00000073
s=1.00000000942659
mult=np.where(D[:,0]==D[:,1],1,2).astype(float)
base=tab[h[:,0],h[:,1]]*lam
X0=h[:,4]/1e5+base
T0=np.array(j['orientation'])
N=len(h)
L=np.arange(N)
lib=c.CDLL('./slopes.so')
lib.run98.restype=None
ptr=lambda a:c.c_void_p(a.ctypes.data)

# For every group k, direction t and point i, form the tangent
#     A[k,t,i] @ y <= B[k,t,i]
# at the reference order. y is the vector of total heights (before
# the common final scaling s), with zero for every later group.
# The derivative is retained even for a square that was originally later.
# The factor 10000 puts the inequalities on a useful scale for HiGHS.
def evaluate(x=X0,o=L,ks=L,ts=(0,1,2,3),d=4):
 q=[];inv=np.argsort(o)
 for k in ks:
  a,b=D[k]
  for t in ts:
   for i in range(d+1):
    for m in range(d+1):
     # The hole thickness is encoded in eighths of a side.
     r=(i,d-i,m,d-m)[t]
     p,u=a+i/d,b+m/d
     q.append([36*inv[k]+9*t+int(r*8/d),p,u,p,u])
 query=np.array(q,float)
 y=np.empty((len(q),1+N))
 order=np.argsort(query[:,0])
 lo=xv[o]
 xw=(x-base)[o]
 qr=query[order]
 lib.run98(32,N,ptr(lo),ptr(xw),len(q),ptr(qr),ptr(y),ptr(tab))
 out=y[np.argsort(order)].reshape(len(ks),len(ts),-1,N+1)
 A=out[:,:,:,1:][:,:,:,inv]
 B=1-out[:,:,:,0]+np.sum(A*(x[None,None,None,:]*(inv[None,:]<=inv[ks,None])[:,None,None,:]),axis=-1)
 return A*1.e4,B*1.e4
def mass(x):
 return (mult@(x-base),s*(lam*1445165795/921600000+mult@(x-base)/(96*32)**2))


# Find the last group and clock with the least worst tangent value
# against the remaining groups. Remove it and continue backwards.
def peel(x):
 Y=np.einsum('ktij,j->kti',A,x)-B
 o=[];t=np.zeros(N,int)
 for i in range(N):
  M=Y.max(axis=2)
  k,d=divmod(M.argmin(),4)
  t[k]=d;o.append(k)
  Y-=A[:,:,:,k]*x[k]
  Y[k]=1.e9
 return np.array(o[::-1]),t
def save(path,x,o,t):
 xs=np.round((x-base)*1e5).astype(int)
 js={'G':32,'groups':np.c_[xv,xs][o].tolist(),'orientation':t[o].tolist()}
 Path(path+'.json').write_text(json.dumps(js))


# For that order refit all 107 heights by linear programming. Start
# with the worst sample per group and add any violated inequalities.
def alt(o,t,x0):
 inv=np.argsort(o)
 AA=A[L,t]*(inv[None,:]<=inv[:,None])[:,None,:]
 BB=B[L,t]
 R=(AA@x0)-BB
 active=np.zeros_like(R,dtype=bool)
 active[L,R.argmax(axis=1)]=True
 minx=np.ones(N)*.00002
 for i in range(10):
  r=linprog(-mult,AA[active],BB[active],bounds=np.c_[minx,base+7.65],method='highs')
  if not r.success:return
  R=AA@r.x-BB
  if R.max()<1e-6:return r
  K=L[R.max(axis=1)>1e-6]
  active[K,R[K].argmax(axis=1)]=True


# Restart from the reference, random perturbations, and earlier winners.
def loop():
 best=0;bestx=None
 for k in range(18):
  x=X0.copy() if (not k or k%3==0) else bestx.copy()
  if k:
   if k%2 and k<12:x=(base+.0001)+rng.uniform(0,1,N)
   else:x=np.maximum(base+.0001,x+rng.uniform(-1,1,N)*rng.uniform(0,1))
  last=0.
  for j in range(12):
   o,t=peel(x)
   r=alt(o,t,x)
   if r is None:break
   x=r.x;score=mass(x)[0]
   if score<last+.0001:break
   last=score
   if score>best:
    best=score;bestx=x.copy();save('candidate',x,o,t)
    print('BEST',k,j,mass(x),'moved',np.sum(o!=L),'clocks',np.sum(t!=T0),'negative',sum(x<base),flush=True)
  print('round',k,last,flush=True)

if __name__=='__main__':
 rng=np.random.default_rng(7)
 A,B=map(np.ascontiguousarray,evaluate())
 loop()
