import json,numpy as np,time,sys,ctypes as ct,os
from pathlib import Path
from scipy.optimize import linprog
root=Path(__file__).resolve().parent
lib=ct.CDLL(str(root/'move.so'));lib.run98.restype=None
def load(src='../ar.json'):
 global g,P,T,x0,M,rho,W,tab
 data=json.load(open(src));assert data['G']==32
 g=np.ascontiguousarray(data['groups'],dtype=np.int32)
 P=32*g[:,:2]+g[:,2:4]
 T=np.array(data['orientation'])
 W=1.+(P[:,0]!=P[:,1])
 tab=np.array(list(map(int,open(root.parent/'v96_c98a_record.dat').read().split()))[1:1+96**2],dtype='float64').reshape(96,96)/1e5
 rho=tab[g[:,0],g[:,1]]*1.00000073
 x0=g[:,4].astype(float)/1e5
 M=np.ascontiguousarray(g[:,:4],dtype=np.int32)
load()
def call(x,q):
 x=np.ascontiguousarray(x,dtype=np.float64)
 q=np.ascontiguousarray(q,dtype=np.float64)
 y=np.empty((len(q),len(x)+1))
 p=lambda a:ct.c_void_p(a.ctypes.data)
 lib.run98(32,len(x),p(M),p(x),len(q),p(q),p(y),p(tab))
 return y
def mass(x):return (1.00000073*1445165795/921600000+(W@x)/3072**2)*1.00000000942659
def grid(d,ks=None):
 if ks is None:ks=range(len(x0))
 return [(4*k+T[k],x+i/d,y+j/d,x+i/d,y+j/d) for k in ks for x,y in [P[k]] for i in range(d+1) for j in range(d+1)]
def points(B):
 return [(4*k+T[k],x+(i+r)/d,y+(j+s)/d,x+(i+.5)/d,y+(j+.5)/d) for k,i,j,d in B for x,y in [P[k]] for r in (0,1) for s in (0,1)]
def split(B):
 return [(k,2*i+r,2*j+s,2*d) for k,i,j,d in B for r in (0,1) for s in (0,1)]
def save(x,file):
 data=dict(G=32,groups=[list(map(int,h[:4]))+[int(round(t*1e5))] for h,t in zip(g,x)],orientation=T.tolist())
 Path(file+'.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
def report(x):
 print('sum %.6f mass %.14f min %.5f max %.6f'%(W@x,mass(x),x.min(),x.max()),'negative',np.sum(x<0),'under 1e-5',np.sum(abs(x+rho)<1.e-5),flush=True)
def solve(x,q,m=2.e-6,mn=None,mx=3.5):
 t=time.time();Y=call(x,q)
 print('time',time.time()-t,'at old',Y[:,0].max(),flush=True)
 A=Y[:,1:];b=1-m-Y[:,0]+A@x
 if mn is None:mn= -rho+0.00002
 r=linprog(-W,A*1e5,b*1e5,bounds=np.c_[mn+0*rho,0*rho+mx],method='highs')
 assert r.success,r.message
 report(r.x)
 return r.x
