import numpy as np, sys, ctypes as ct
from scipy.optimize import linprog
from generate import raw,write
X,Y=np.array(raw[7:7+2*96**2],float).reshape(2,96,96)/1e5
T=np.array(raw[-97**2:],float).reshape(97,97)
L=np.min([T[i:i+96,j:j+96] for i in (0,1) for j in (0,1)],axis=0)
U=np.max([T[i:i+96,j:j+96] for i in (0,1) for j in (0,1)],axis=0)
lib=ct.CDLL('./gram.so')
lib.gram.argtypes=[ct.c_void_p]*4+[ct.c_int]*2+[ct.c_double]*2+[ct.c_void_p]
lib.gram.restype=None
ptr=lambda a:ct.c_void_p(a.ctypes.data)
def setup(cut):
 global cells,idx,n,b0,W,axis,ub
 cells=sorted([tuple(map(int,z)) for z in np.argwhere(np.triu(L>=cut))],key=lambda z:-L[z])
 idx=np.zeros_like(Y,dtype=np.int32)
 n=len(cells)
 for i,(x,y) in enumerate(cells):idx[x,y]=idx[y,x]=i+1
 b0=np.array([Y[z] for z in cells])
 W=np.bincount(idx.ravel())[1:]
 axis=np.array([np.bincount(row,minlength=n+1)[1:] for row in idx])
 ub=96*1.9992-(X+Y).sum(axis=1)
 print('cells',n,'threshold',min(L[z] for z in cells))
def grid(cut,q):
 s=set()
 for i,j in np.argwhere(np.triu(U>=cut)):
  for u in range(q+1):
   for v in range(q+1):
    x=i+u/q;y=j+v/q
    if x>y:continue
    tau=((q-max(u,v))*T[i,j]+min(u,v)*T[i+1,j+1]+max(0,u-v)*T[i+1,j]+max(0,v-u)*T[i,j+1])/q
    if tau>=cut:s.add((x,y))
 return np.array(sorted(s))
def gram(pts,N):
 g=np.zeros((len(pts),n+1,n+1))
 for r,(x,y) in zip(g,pts):lib.gram(ptr(T),ptr(X),ptr(Y),ptr(idx),n+1,N,x,y,ptr(r))
 return g
def optimise(g,eps,upper=.5,nonneg=False):
 x=np.zeros(n);rs=[]
 A=axis;bb=ub+1.e-10
 for i in range(16):
  z=np.r_[1,x];M=g@z;grad=2*M[:,1:];v=M@z
  A=np.vstack((A,grad*1e3));bb=np.r_[bb,1e3*(1-eps-v+grad@x)]
  opt=linprog(-W,A,bb,bounds=np.c_[np.zeros(n) if nonneg else -b0,np.full(n,upper)])
  if not opt.success:return None
  diff=max(abs(x-opt.x));x=opt.x
  if diff<1e-6:break
 return np.maximum(-np.rint(b0*1e5),np.floor(x*1.e5+1.e-6)).astype(int)
if __name__=='__main__':
 cut,q,N=map(int,sys.argv[1:4])
 setup(cut)
 pts=grid(cut,q);g=gram(pts,N)
 print('grid',len(pts),'initial',g[:,0,0].max(),pts[g[:,0,0].argmax()])
 for eps in [.001,.0007,.0005,.00035,.00025,.00015,.0001]:
  v=optimise(g,eps)
  if v is None:continue
  z=np.r_[1,v/1e5];r=(g@z)@z
  print('slack',eps,'max',r.max(),pts[r.argmax()],v.tolist())
  write(dict(zip(cells,v)),'y%d_%d.dat'%(cut,round(eps*1e6)))
