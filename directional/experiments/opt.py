import json, time, ctypes as ct, os
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
import sys
src=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(src))
import verify_c98a as V
from fractions import Fraction as Q
h=V.load_table(src/'v96_c98a_record.dat')
tab=np.array(h,dtype=float)/1e5
G,groups=V.load_patch(src/'patch_c98a.json')
loc=np.ascontiguousarray([t[:4] for t in groups],dtype=np.int32)
h0=np.array([t[4] for t in groups])/1e5
lib=ct.CDLL('./slope.so')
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
def points(res=2,loc=loc,G=G):
 return [(k,x+i/res,y+j/res,x+i/res,y+j/res) for k,(x,y) in enumerate(pos(loc,G)) for i in range(res+1) for j in range(res+1) if x!=y or i<=j]
def lp(x,Y,margin=1e-6,cap=5.,loc=loc):
 A=Y[:,1:];b=(1.-margin)-Y[:,0]+A@x
 r=linprog(-count(loc),A*1e5,b*1e5,bounds=(.0001,cap),method='highs')
 if not r.success: print(r.message); return
 return r.x
def mass(x,loc=loc,G=G):
 e=count(loc)@x
 return (float(V.LAM)*1445165795/921600000+e/(G*96)**2)*float(V.S_SCALE)
