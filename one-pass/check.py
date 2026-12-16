#!/usr/bin/env python3
"""Exact check of the constant-height final rectangle. Run python3 -I check.py.
Uses Kawane's input and the inherited angular maxima for the old sweep.
See OnePass98a.pdf and README.md for the argument, sources and scope.
"""
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import sys

N, D, U = 96, 256, 100000
lam = Q(100000073, 10**8)
delta = 1-lam*Q(6065,U)
area = Q(2 * (92-28) * 24, (N*D)**2)
PI = Q(314159265, 10**8)  # strict lower bound
B = [996602,996554,996526,996513,996521,996546,996581,996624,
     996675,996732,996796,996867,996942,997023,997108,997197,
     997290,997387,997488,997591,997698,997807,997920,998035,
     998153,998273,998395,998520,998646,998775,998906,999039]

def need(ok, msg):
    if not ok:
        raise ValueError(msg)

def read_table():
    data = Path(__file__).with_name("v96_c98a_record.dat").read_bytes()
    need(sha256(data).hexdigest() ==
         'f1a6d53554df77e30b2fc91056174dcd0058b105259b0fb18fa77b19f2109a8c',
         'Table or clock changed')
    numbers = list(map(int, data.split()))
    need(numbers[0] == N and len(numbers) == 1+N*N+(N+1)**2, 'Bad size')
    h = [numbers[1+i*N:1+(i+1)*N] for i in range(N)]
    need(h == [list(row) for row in zip(*h)], 'Asymmetry')
    need(min(map(min,h)) >= 0 and max(map(max,h)) == 795012, 'Height range')
    need(sum(map(sum,h)) == 1445165795 and h[90][90] == 6065, 'Mass')
    t = [numbers[1+N*N+i*(N+1):1+N*N+(i+1)*(N+1)] for i in range(N+1)]
    need(t == [list(row) for row in zip(*t)], 'Clock asymmetry')
    for i in range(N):
        for j in range(N):
            if t[i][j]==t[i+1][j+1]:
                need(t[i][j] not in (t[i+1][j],t[i][j+1]), 'Flat triangle')
    # Reconstruct the original table with the same clock from its 157
    # upper-triangular changes. Check the support of the actual difference.
    previous = [row[:] for row in h]
    for line in Path(__file__).with_name('before.txt').read_text().splitlines():
        i,j,value=map(int,line.split())
        need(0<=i<=j<N, 'Invalid coordinate')
        previous[i][j]=previous[j][i]=value
    lines = [str(N)]+[' '.join(map(str,row)) for row in previous+t]
    raw = ('\n'.join(lines)+'\n').encode()
    need(sha256(raw).hexdigest()==
         'ef71152a939fad489ba86d605464966d45562c4fd32259003a35aa72ca5f962f',
         'Reconstructed Alswek123 input')
    changes = [(i,j) for i in range(N) for j in range(N) if h[i][j]!=previous[i][j]]
    minimum = min(t[i+a][j+b] for i,j in changes for a in (0,1) for b in (0,1))
    need(len(changes)==299 and minimum==1901028 and minimum>1900000,'Early region')
    print('Same clock, 299 modified cells, minimum vertex time',minimum)
    return h

def atan(q, terms):
    return sum(Q((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(terms))

def old_sweep():
    # (bin count, maximum accepted numerator). These transcripts are inputs.
    early = [(2560,8422049967282687), (5120,16844099800291015),
             (10240,33688198666096682), (16384,53901104058291237),
             (16384,53901094566748863), (16384,53881984410588252)]
    tail = [(2560,8422049506752382), (5120,16844099228711172),
            (10240,33688197573709737), (16384,53900938126127996),
            (16384,53872652149808660)]
    k = max(Q(v,b*10**12) for b,v in early+tail)
    need(3*lam**2*k < (1-Q(1,10**8))*PI**2, 'Exterior coefficient')
    print('Inherited angular maximum', k, '(transcripts used as inputs)')

def capacity(h):
    # In cell coordinates use b*y=a*x+c. The chord load is affine
    # between consecutive integer intercepts c. At integer c, spacing
    # 1/abs(a) resolves every crossing of a cell edge.
    def line(a,b,c):
        w = abs(a)
        v = 0
        for i in range(N*w):
            j = (a*(2*i+1)+2*w*c)//(2*w*b)
            if 0 <= j < N:
                v += h[i//w][j]
        return Q(v,N*U*w*b)
    caps = {}
    for b in range(1,5):
        caps[b] = max(line(a,b,c) for a in range(-b,b+1)
                      if a and gcd(a,b)==1
                      for c in range(-N*max(0,a),N*(b-min(0,a))+1))
    caps[1] = max(caps[1], Q(max(map(sum,h)),N*U))
    caps[5] = Q(max(map(max,h)),5*U)
    near = max([Q(sum(h[90]),N*U)] + [line(1,1,c) for c in (-1,0,1)]
               + [line(-1,1,c) for c in (181,182)])
    need(caps[1] == Q(9599039,4800000), 'Height one')
    need(max(near,*(caps[b] for b in range(2,6))) < Q(8,5), 'Near lines')
    need(max(lam*caps[1],lam*Q(8,5)+delta*Q(88,N*D)) < 2,'Line loads')
    print('Maximum base load at height 1', caps[1], 'near axes/diagonals',near)

def ceil(p,q):
    return -((-p)//q)

def square_integral(a,b,left,right):
    """Upper bound for integral (a+b/m)^2 dm rounded up in integer units."""
    p,q = left.numerator,left.denominator
    r,s = right.numerator,right.denominator
    w,e = r*q-p*s,r*q+p*s
    need(w>0, 'Slope order')
    total = ceil(a*a*w,q*s)
    if b:
        need(p>0,'Singular first interval')
        total += ceil(b*b*w,p*r)
        # log(right/left) = 2 atanh(w/e). Use six odd powers. Only
        # positive cross terms require the geometric remainder.
        cross = 4*a*b
        for j in range(1,12,2):
            total += ceil(cross*w**j,j*e**j)
        if cross>0:
            total += ceil(cross*w**13,13*e**11*(e*e-w*w))
    return total

def corners(h):
    out = defaultdict(int)
    for x,row in enumerate(h):
        for y,value in enumerate(row):
            for dx in (0,1):
                for dy in (0,1):
                    out[(D*(x+dx), D*(y+dy))] += value if dx!=dy else -value
    return [(x,y,c) for (x,y),c in out.items() if c]

def chart(table,point,centre):
    # Sum c*[m*(x-X)+Y-y]_+/m. For negative c, fix the active
    # branch using the centre, retaining the coefficients at the vertex.
    changes = defaultdict(lambda:[0,0])
    a=b=0
    for x,y,c in table:
        X,Y = point if c>0 else centre
        dx,dy = x-X,Y-y
        need(dy!=0,'Horizontal grid line')
        da,db = c*(x-point[0]),c*(point[1]-y)
        if dy>0:
            a+=da
            b+=db
        if dy*(dx+dy)<0:
            m = Q(-dy,dx)
            sign = 1 if dx>0 else -1
            changes[m][0]+=sign*da
            changes[m][1]+=sign*db
    need(b==0,'Nonzero pole at zero')
    left = Q(0)
    total=0
    for right,(da,db) in sorted(changes.items()):
        total+=square_integral(a,b,left,right)
        a+=da
        b+=db
        left=right
    return total+square_integral(a,b,left,Q(1))

def charts(p):
    x,y=p
    return [(x,y),(y,x),(x,N*D-y),(y,N*D-x)]

def point(u,v):
    return (91*D-u-v,91*D-u+v)

def init_worker(h):
    global tables
    c,r=corners(h),corners([row[::-1] for row in h])
    tables=(c,c,r,r)

def strip(j):
    def risk(p,z):
        total=sum(chart(table,q,mid) for table,q,mid in
                  zip(tables,charts(p),charts(z)))
        return Q(3*total,(N*D*U)**2)/PI**2
    u=28+2*j
    largest=max(risk(point(u+i,v+k),point(u+1,v+1))
                for v in range(0,12,2) for i in (0,2) for k in (0,2))
    need(largest<=Q(B[j],10**6), 'Full chords in strip '+str(j))
    # sqrt(x)+sqrt(y) < sqrt(z) iff z-x-y>0 and (z-x-y)^2>4xy.
    x=lam**2*Q(B[j],10**6)
    y=delta**2*6*area*Q(92-u,64)/PI**2
    gap=Q(99991,100000)-x-y
    need(gap>0 and gap*gap>4*x*y, 'Terminal risk in strip '+str(j))
    return ceil(largest.numerator*10**6,largest.denominator)

def boxes(h):
    need(len(B)==32, 'Strip count')
    workers=int(sys.argv[1]) if len(sys.argv)>1 else 1
    with ProcessPoolExecutor(max_workers=workers,initializer=init_worker,initargs=(h,)) as pool:
        for j,limit in enumerate(pool.map(strip,range(32))):
            print('u = %2d to %2d    full chord ceiling %d/10^6    PASS' %
                  (28+2*j,30+2*j,limit),flush=True)

def main():
    need(16*atan(5,8)-4*atan(239,3)>PI,'Machin bound')
    h=read_table()
    old_sweep()
    capacity(h)
    boxes(h)
    need(area==Q(1,196608),'Rectangle area')
    mass=lam*Q(sum(map(sum,h)),N*N*U)+delta*area
    old=Q(12948729704808197407,8257536000000000000)
    need(mass==Q(1849819204062653201,1179648000000000000),'Mass changed')
    need(mass>Q('1.5681111688')>old,'Decimal comparison')
    print('PASS 192 boxes, 768 vertex evaluations, 32 strip inequalities')
    print('Mass',mass,'> 1.5681111688')
    print('Gain over Wright',mass-old)

if __name__=='__main__':
    main()
