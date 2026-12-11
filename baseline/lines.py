"""Exact mass, primitive line and scaling checks. No third-party packages."""
from fractions import Fraction as F
from math import gcd
from pathlib import Path
from hashlib import sha256
if not __debug__:raise RuntimeError('Run without -O')
def read(name,n,digest):
 a=Path(name).read_bytes()
 assert sha256(a).hexdigest()==digest
 t=[list(map(int,row.split())) for row in a.decode('ascii').splitlines()]
 assert len(t)==n and all(len(r)==n for r in t)
 assert t==list(map(list,zip(*t)))
 return t
H=read('h.in',40,'ab4cb6874e6927d74b2eacaf9d4de473fbfc25386b242f26f710cb60f94b0ec5')
P=read('t.in',41,'004c26edbf39ab8d4bfcc063c04a6f90ffcafb555085b24e48285ca9e8ec2df2')
assert all(0<=v<=55661110 for r in H for v in r)
assert all(abs(v)<10**8 for r in P for v in r)
assert sum(v==0 for r in H for v in r)==31
M=F(sum(map(sum,H)),1600*10**7)
B=F(max(map(max,H)),10**7)
assert M==F(12480795587,8000000000) and B==F('5.566111')
def load(a,b):
 if not b:return F(max(map(sum,H)),40*10**7)
 c=abs(b);tot={}
 for i in range(40):
  for j in range(40):
   for w in range(1,a+c):
    s=a*j-b*i-max(b,0)+w
    tot[s]=tot.get(s,0)+H[i][j]*min(w,a,c,a+c-w)
 return F(max(tot.values()),40*a*c*10**7)
directions={(a,b):load(a,b) for a in [1,2] for b in range(-a,a+1) if gcd(a,b)==1}
A=max(B/3,max(directions.values()))
assert A==F(797520093,400000000)
def atan(q,k):
 return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(k))
lo=16*atan(5,12)-4*atan(239,5)
hi=16*atan(5,13)-4*atan(239,6)
assert F('3.1415926')<lo<hi<F('3.1415927')
K=F('3.28986')
assert hi**2*A**2<12*K and lo**2*M**2>3*K*F('1.56010135')**2
if __name__=='__main__':
 print('M',M,'B',B,'A',A,'K',K)
 for key,v in directions.items():print(key,v,float(v))
 print('Mass, line loads and final arithmetic passed.')
