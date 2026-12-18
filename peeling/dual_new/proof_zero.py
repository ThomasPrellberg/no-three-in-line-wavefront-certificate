"""Rational upper certificate for fixed 107-group moving-clock angular tests."""
from collections import defaultdict
from functools import lru_cache
from math import gcd
import json
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from concurrent.futures import ProcessPoolExecutor
BASE=Path(__file__).resolve().parent
def require(c):
    if not c: raise ValueError("certificate condition failed")
def read(name,sha=None):
    raw=(BASE/name).read_bytes()
    if sha: require(sha256(raw).hexdigest()==sha)
    return raw
T=list(map(int,read("../v96_c98a_record.dat","f1a6d53554df77e30b2fc91056174dcd0058b105259b0fb18fa77b19f2109a8c").split()))
point=json.loads(read("../win.json","ad726619c2388b15a5ae860f4e7d716def81d81350add5e9656daec7753145a4"))
import sys
require(len(sys.argv)==1 or sys.argv[1:] in (["--signed"],["--nonnegative"]))
signed=sys.argv[1:]==["--signed"]
require(signed)
prices=json.loads(read("zero.json"))
N,G,d=96,32,8192
require(d==prices['den'] and point['G']==G and T[0]==N)
rows=point['groups']
orientation=point['orientation']
L=N*G*d
U=10**13
s=F(100000000942659,10**14)
lam=F(100000073,10**8)
W=10**34
n=len(rows)
y=[v*1000 for v in prices["ref"]]
require(len(y)==n)
wt=[1 if (i,a)==(j,b) else 2 for i,j,a,b,e in rows]
require(all(type(e)==int for e in y))
require(n==107 and sum(wt)==194 and len(orientation)==n)
require(all(T[1+i*N+j]==T[1+j*N+i] for i in range(N) for j in range(N)))
# u_j denotes the optimisation variable. In signed mode it is the TOTAL
# pre-scale height, in nonnegative mode the added height (excess).
# baseline[j] is lambda*rho in units of 1/U. y is the fixed reference
# excess vector in the same units, so y_ref is its coordinate as a u_j.
baseline=[T[1+i*N+j]*100000073 for i,j,a,b,e in rows]
require(all(b>0 for b in baseline))
dead=[k for k,(r,b) in enumerate(zip(rows,baseline)) if b+r[-1]*10**8<10**8]
require(len(dead)==32)
for k in dead:y[k]=-baseline[k]
offset=baseline if signed else [0]*n
y_ref=[a+b for a,b in zip(y,offset)]
require(min(y_ref)>=0)
def rect(C,x,y,w,h):
    C[x,y]-=h; C[x+w,y+w]-=h; C[x+w,y]+=h; C[x,y+w]+=h
def origin(row):
    i,j,a,b,_=row
    return (i*G+a)*d,(j*G+b)*d
def add(C,row,h):
    x,y=origin(row)
    rect(C,x,y,d,h)
    if x!=y:rect(C,y,x,d,h)
base=defaultdict(int)
for i in range(N):
    for j in range(N):
        rect(base,i*d*G,j*d*G,d*G,T[1+i*N+j]*100000073)
base={k:c for k,c in base.items() if c}
# The bounds are integers in units 1/W. log(a/b) via atanh((a-b)/(a+b)).
def series(a,b):
    require(b<=a<=2*b)
    u,v=a-b,a+b
    p,q=2*W*u,v; total=0; j=1
    while p>=q:
        total+=p//(j*q)
        j+=2;p*=u*u;q*=v*v
    # Each division loses <1 unit, and the tail is less than 9/8 units.
    return total,total+j//2+2
LO2,HI2=series(2,1)
@lru_cache(maxsize=4096)
def logb(a,b):
    k=0
    while a>2*b:b*=2;k+=1
    lo,hi=series(a,b)
    return k*LO2+lo,k*HI2+hi
def down(a,X): return a*X[0 if a>=0 else 1]
def up(a,X): return a*X[1 if a>=0 else 0]
def chart(C,D,x,y,flip,swap,lo,hi):
    # Each corner is c*(u+v/m)_+. Save changes of both chord and directional derivatives.
    change={};a=b=0
    def eventkey(p,q):
        g=gcd(p,q);p//=g;q//=g
        require(0<=p<q<=L and L*L<2**56)
        key=(p<<56)//q
        item=change.setdefault(key,[p,q,0,0,[]])
        require(item[:2]==[p,q])
        return item
    first=eventkey(0,1)
    for (i,j),h in C.items():
        derivatives=D.get((i,j))
        if not h and not derivatives:continue
        u=i-x;v=y-j
        sign=1
        if flip:v=-v;sign=-1
        if swap:u,v=-v,-u
        if v>0 or (v==0 and u>0):
            a+=sign*h*u;b+=sign*h*v
            if derivatives:first[4].append((sign*u,sign*v,derivatives))
        if v*(v+u)<0:
            E=eventkey(abs(v),abs(u))
            sg=sign if u>0 else -sign
            E[2]+=sg*h*u;E[3]+=sg*h*v
            if derivatives:E[4].append((sg*u,sg*v,derivatives))
    require(b==0)
    p,q=0,1; F0=F1=H0=H1=R=Rhi=0
    # Traverse backwards. F bounds the suffix integral of C, H that of C/m,
    # omitting the initial interval in H since all initial slope poles cancel.
    seq=[change[k] for k in sorted(change)]
    a+=sum(E[2] for E in seq);b+=sum(E[3] for E in seq)
    r,t=1,1
    for p,q,da,db,terms in reversed(seq):
        delta=r*q-p*t
        require(delta>0)
        w=W*delta//(q*t)
        if p:
            z=W*delta//(p*r)
            log=logb(r*q,p*t)
        else:
            require(b==0)
            z=0;log=(0,0)
        X=(w,w+1); Z=(z,z+1)
        F0+=down(a,X)+down(b,log);F1+=up(a,X)+up(b,log)
        H0+=down(a,log)+down(b,Z);H1+=up(a,log)+up(b,Z)
        R+=a*a*w+down(2*a*b,log)+b*b*z
        Rhi+=a*a*(w+1)+up(2*a*b,log)+b*b*(z+1)
        for u,v,indices in terms:
            for j,c in indices:
                lo[j]+=down(c*u,(F0,F1))+down(c*v,(H0,H1))
                hi[j]+=up(c*u,(F0,F1))+up(c*v,(H0,H1))
        a-=da;b-=db;r,t=p,q
    return R,Rhi
def cut(C,row,h,px,py,t):
    # Remove from each copy everything strictly after the receiver.
    x,y=origin(row)
    l,r,b,u=[(0,px,0,d),(px,d,0,d),(0,d,0,py),(0,d,py,d)][t]
    def remove(x0,x1,y0,y1):
        C[x0,y0]+=h; C[x1,y1]+=h; C[x1,y0]-=h; C[x0,y1]-=h
    remove(x+l,x+r,y+b,y+u)
    if x!=y:remove(y+b,y+u,x+l,x+r)
def constraint(sample):
    k,px,py,z=sample
    require(all(type(a)==int for a in sample) and 0<=k<n and 0<=px<=d and 0<=py<=d and z>0)
    require(k not in dead)
    C=defaultdict(int,base);D=defaultdict(list)
    for j,row in enumerate(rows):
        i,l=row[:2]
        add(C,row,y[j] if j<=k else -T[1+i*N+l]*100000073)
        if j<=k:
            delta=defaultdict(int);add(delta,row,1)
            if j==k:
                cut(C,row,y[j]+T[1+i*N+l]*100000073,px,py,orientation[k])
                cut(delta,row,1,px,py,orientation[k])
            for v,c in delta.items():
                if c:D[v].append((j,c))
    x,y0=origin(rows[k]);lo=[0]*n;hi=[0]*n
    R=sum(chart(C,D,x+px,y0+py,f,r,lo,hi)[0] for f in range(2) for r in range(2))
    # pi < 3.141592653589794 (also verified by Machin below).
    B=F(3141592653589794,10**15)**2*(L*U)**2*W/(3*s*s)
    rhs=B-R+2*sum(a*b for a,b in zip(hi,y_ref))
    return [2*U*z*v for v in lo],z*rhs
def main():
    def atan(t,n):return sum(F((-1)**j,(2*j+1)*t**(2*j+1)) for j in range(n))
    require(16*atan(5,17)-4*atan(239,8)<F(3141592653589794,10**15))
    with ProcessPoolExecutor(max_workers=1) as pool:
        terms=list(pool.map(constraint,prices["samples"]))
    left=[sum(a[j] for a,b in terms) for j in range(n)]
    c=min(F(a,b) for k,(a,b) in enumerate(zip(left,wt)) if k not in dead)
    require(c>0)
    total=sum(b for a,b in terms)/c
    extra=total-F(sum(m*b for m,b in zip(wt,offset)),U)
    bound=s*(lam*F(sum(T[1:1+N*N]),N*N*10**5)+extra/(N*G)**2)
    print('Mode', 'signed excess, zero for the 32 omitted groups and positive remaining heights' if signed else 'nonnegative excess')
    print("Exact upper",bound)
    print(len(terms),'test points. Total excess <',-(-extra*10**7//1),'/10^7')
    print('Moving clock bound <',-(-bound*10**15//1),'/10^15')
    require(bound<F(1568118226932918 if signed else 1568116320148652,10**15))
    print("PASS. Fixed scale, support, group order and directional clocks.")
if __name__=='__main__':main()
