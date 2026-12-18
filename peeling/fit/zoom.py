import explore as E
import json,numpy as np
from scipy.optimize import linprog
E.load('../win.json')
drop=np.flatnonzero(E.x0+E.rho<1.e-5)
other=np.setdiff1d(np.arange(107),drop)
u=np.minimum(7.65,9.99-E.rho);l=np.ceil(-1e5*E.rho)/1e5
u[drop]=l[drop]=-E.rho[drop]
d=json.load(open('../target.json'))
x=np.array(d['ref'])*1e-10;x[drop]=l[drop]
D=d['den'];near={(k,a,b) for k,a,b,w in d['samples']}
for j in range(4):
 q=E.grid(2,other)
 for k,a,b in sorted(near):
  X,Y=E.P[k]+np.array([a,b])/D
  q.append((4*k+E.T[k],X,Y,X,Y))
 y=E.call(x,q);A=y[:,1:];v=y[:,0]
 margin=2.80e-6
 r=linprog(-E.W,1e6*A,1e6*(1-margin-v+A@x),bounds=np.c_[l,u],method='highs')
 assert r.success
 x=np.maximum(l,np.floor(r.x*1e5+1e-7)/1e5);x[drop]=l[drop]
 print(j,len(q),v.max(),E.mass(x),flush=True)
 E.save(x,'../zoom')
 p=E.Path('../zoom.json');out=json.loads(p.read_text());out['zero']=drop.tolist();p.write_text(json.dumps(out,separators=(',',':'))+'\n')
 h=[32,16,8,4,2,1][j]
 active=set()
 for pt,c in zip(q,r.ineqlin.marginals):
  if c>=-1.e-12:continue
  k=int(pt[0]//4);a,b=np.rint((np.array(pt[1:3])-E.P[k])*D).astype(int)
  active.update((k,xx,yy) for xx in [a-h,a,a+h] for yy in [b-h,b,b+h] if 0<=xx<=D and 0<=yy<=D)
 near.update(active)
