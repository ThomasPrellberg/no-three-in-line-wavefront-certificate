import explore as e
import numpy as np,sys
cut,q,N=map(int,sys.argv[1:4]);e.setup(cut)
G=e.grid(cut,q); print(len(G),e.cells)
g=e.gram(G,N)
print('base',g[:,0,0].max(),G[g[:,0,0].argmax()])
def winners(g0,h,box):
 v=e.optimise(g0,h/1e6,box)
 if v is None:return None
 z=np.r_[1,v/1e5];r=(g0@z)@z
 return (r,v)
def near(pts,d):
 return np.unique((pts[:,None,:]+np.array([[i,j] for i in range(-1,2) for j in range(-1,2)])/d).reshape(-1,2),axis=0)
def clock(pt):
 x,y=pt.T;i=np.minimum(95,x.astype(int));j=np.minimum(95,y.astype(int))
 a=x-i;b=y-j
 return (1-np.maximum(a,b))*e.T[i,j]+np.minimum(a,b)*e.T[i+1,j+1]+np.maximum(a-b,0)*e.T[i+1,j]+np.maximum(b-a,0)*e.T[i,j+1]
def refine(g,G,hs):
 for d in [2*q,4*q,8*q,16*q]:
  pts=[]
  for h in hs:
   rv=winners(g,h,.65)
   if rv is None:continue
   r,v=rv
   print('round',d,h,e.W@v,r.max(),G[r.argmax()],flush=True)
   order=np.argsort(-r)
   selected=[]
   for i in order:
    if len(selected)>=30 or r[i]<.9999-h/1e6:break
    if not selected or np.min(np.max(np.abs(G[selected]-G[i]),axis=1))>=1.8/d:selected.append(i)
   pts.extend(G[selected])
  if not pts:break
  cand=near(np.array(pts),d)
  cand=cand[(cand[:,0]<=cand[:,1]) & (cand[:,1]<=96)]
  cand=cand[clock(cand)>=cut]
  old=set(map(tuple,G))
  new=np.array([p for p in cand if tuple(p) not in old])
  if not len(new):break
  g=np.concatenate([g,e.gram(new,1536)]);G=np.vstack([G,new])
 return g,G
hs=list(map(int,sys.argv[4:]))
g,G=refine(g,G,hs)
for h in hs:
 rv=winners(g,h,.65)
 if rv is None:continue
 r,v=rv;print('slack',h,'max',r.max(),G[r.argmax()],v.tolist())
 e.write(dict(zip(e.cells,v)),'f%d_%d.dat'%(cut,h))
