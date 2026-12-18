import explore as E,os,time
import numpy as np
from scipy.optimize import linprog
import sys
def loop(init='../ar.json',out='signed',depth=8,margin=4e-6,hi=7.6,signed=True,first=2):
 E.load(init)
 q=E.grid(first)
 X=E.x0.copy()
 # Permit negative offsets, round the lower limit UP to an integer in the final units.
 lower=np.ceil(-1e5*E.rho)/1e5 if signed else 0*E.rho
 upper=np.minimum(hi,9.99-E.rho)
 A=[];b=[];last=None
 for it in range(42):
  t=time.time()
  if len(q):
   Y=E.call(X,q)
   A.append(Y[:,1:]);b.append(1-margin-Y[:,0]+Y[:,1:]@X)
  r=linprog(-E.W,np.vstack(A)*1e5,np.concatenate(b)*1e5,bounds=np.c_[lower,upper],method='highs')
  if not r.success:print(r.message);break
  X=np.maximum(np.floor(1e5*r.x+.0000001)/1e5,lower)
  print(it,len(q),end=' ');E.report(X)
  def check(B):
   Q=E.points(B);Y=E.call(X,Q)[:,0].reshape(-1,4)
   return Y
  if it==0:
   focus=[];others=[(k,0,0,1) for k in range(len(E.x0))]
  if it:
   B=focus
  else:B=others
  bad=[];q=[];c=0;worst=0;leaves=[];near=[]
  def test(B):
   nonlocal c,worst
   while len(B):
    B.sort()
    Y=check(B);c+=len(B);nextB=[]
    for box,y in zip(B,Y):
     z=y.max()
     if z>1-margin*.45:
      if box[3]==depth:
       bad.append(box)
       q.extend(E.points([box]))
      else:nextB.append(box)
     else:
      leaves.append(box)
      if z>1-3*margin:near.append(box)
     if box[3]==depth:worst=max(worst,z)
    B=E.split(nextB)
  test(B)
  if not bad and it:
   c=0;leaves=[];near=[]
   test(others)
  print('bad',len(bad),'worst',worst,'leaves',len(leaves),'boxes',c,'seconds',round(time.time()-t,1),flush=True)
  E.save(X,out+'-temp')
  if not bad:
   E.save(X,out)
   return
  focus=bad if depth==8 or not it else sorted(set(bad+focus))
if __name__=='__main__':
 loop(*sys.argv[1:3],depth=int(sys.argv[3]),margin=float(sys.argv[4]),hi=float(sys.argv[5]))
