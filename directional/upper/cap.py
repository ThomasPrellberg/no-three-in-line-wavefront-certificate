"""Exact lower enclosure for angular terms of the 194-subcell exterior."""
from collections import defaultdict
from fractions import Fraction as Q
import json,hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
if not __debug__:raise RuntimeError("Run without -O so input checks remain enabled.")
BASE=Path(__file__).resolve().parent.parent
N=96; G=32; S=2*N*G
A=Q(100000073,10**8)*Q(100000000942659,10**14)
def data():
    dat=(BASE/'v96_c98a_record.dat').read_bytes()
    assert hashlib.sha256(dat).hexdigest()=='f1a6d53554df77e30b2fc91056174dcd0058b105259b0fb18fa77b19f2109a8c'
    vals=list(map(int,dat.split()))
    h=[vals[1+i*N:1+(i+1)*N] for i in range(N)]
    assert h==list(map(list,zip(*h))) and min(map(min,h))>=0
    patch=(BASE/'patch_c98a.json').read_bytes()
    assert hashlib.sha256(patch).hexdigest()=='76071215b503184ed512ef6fcecb8a8cee2a5b33522ae79211f0752ecb028d8e'
    P=json.loads(patch);assert P['G']==G
    tiles=set()
    for a,b,x,y,e in P['groups']:
        assert 0<=x<G and 0<=y<G
        i,j=a*G+x,b*G+y
        tiles.update([(i,j),(j,i)])
    assert len(tiles)==194
    H=defaultdict(int)
    def add(i,j,s,d):
        H[i,j]-=d;H[i+s,j+s]-=d
        H[i+s,j]+=d;H[i,j+s]+=d
    for i in range(N):
        for j in range(N): add(2*i*G,2*j*G,2*G,h[i][j])
    for i,j in tiles:add(2*i,2*j,2,-h[i//G][j//G])
    base_mass=A*(Q(sum(map(sum,h)),N**2*10**5)-Q(sum(h[i//G][j//G] for i,j in tiles),(G*N)**2*10**5))
    return tiles,base_mass,[(i,j,c) for (i,j),c in H.items() if c]
def lower_int(a,b,u,v,p,q,s,t):
    # Integral of (2 * (a+b/m) * (u+v/m) - (a+b/m)^2) over [p/q,s/t].
    w=s*q-p*t; e=s*q+p*t
    assert w>0
    ans=a*(2*u-a)*w//(q*t)
    if b or v:
        assert p>0
        ans+=b*(2*v-b)*w//(p*s)
        c=4*(a*v+b*u-a*b)
        w2=w*w;e2=e*e
        for j in (1,3,5,7,9,11):
            ans+=c*w//(j*e)
            w*=w2;e*=e2
        if c<0:ans+=c*w//(13*(e//e2)*(e2-w2))
    return ans
def chart(corners,Cx,Cy,Px,Py,width,delta):
    events=[];a=b=u=v=0
    for x,y,c in corners:
        ac=x-Cx;bc=Cy-y
        ap=x-Px;bp=Py-y
        assert bc!=0
        if bc>0:
            a+=c*ac;b+=c*bc
        if c>0:
            if bc>0:u+=c*ap;v+=c*bp
            if bc*(bc+ac)<0:
                k=c if ac>0 else -c
                n,d=abs(bc),abs(ac)
                events.append(((n<<32)//d,n,d,k*ac,k*bc,k*ap,k*bp))
        else:
            if bp>0 or (bp==0 and ap>0):u+=c*ap;v+=c*bp
            if bc*(bc+ac)<0:
                k=c if ac>0 else -c
                n,d=abs(bc),abs(ac)
                events.append(((n<<32)//d,n,d,k*ac,k*bc,0,0))
            if bp*(bp+ap)<0:
                k=c if ap>0 else -c
                n,d=abs(bp),abs(ap)
                events.append(((n<<32)//d,n,d,0,0,k*ap,k*bp))
    assert b==v==0
    p=0;q=1;ans=0;minimum=10**20
    def ratio(p,q,s,t,a,b):
        # g_0(m)=(a+b/m)/(100000*S)*A, monotone over the interval.
        # 2g_0 must bound kappa times principal-coordinate distance,
        # which is ≤ 2/S * min(width,delta/(1+m)) in reflected charts.
        n,d=(p,q) if b<0 else (s,t)
        assert n>0
        num=a*n+b*d
        bound=num//(n*width)
        if delta is not None:bound=max(bound,num*(q+p)//(n*q*delta))
        return bound
    for _,s,t,da,db,du,dv in sorted(events):
        if p*t!=s*q:
            ans+=lower_int(a,b,u,v,p,q,s,t)
            minimum=min(minimum,ratio(p,q,s,t,a,b))
            p,q=s,t
        a+=da;b+=db;u+=du;v+=dv
    minimum=min(minimum,ratio(p,q,1,1,a,b))
    return ans+lower_int(a,b,u,v,p,q,1,1),minimum
tiles,M,corners=data()
reflection=[(x,S-y,-c) for x,y,c in corners]
def calc(tile):
    i,j=tile;cx=2*i+1;cy=2*j+1
    scores=[];ratios=[]
    for x in (2*i,2*i+2):
        for y in (2*j,2*j+2):
            score=0
            for a,b,u,v in [(cx,cy,x,y),(cy,cx,y,x)]:
                width=max(abs(a//2-t)+1 for t,w in tiles)
                delta=max(abs(a//2-b//2-t+w)+2 for t,w in tiles)
                s1,r1=chart(corners,a,b,u,v,width,None)
                s2,r2=chart(reflection,a,S-b,u,S-v,width,delta)
                score+=s1+s2
                ratios.extend([r1,r2])
            scores.append(score)
    return min(scores),min(ratios)
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=2) as pool:
        reps=sorted((i,j) for i,j in tiles if i<=j)
        scores=list(pool.map(calc,reps))
    def cap(s):
        d,r=s
        J=d*A**2/(S*10**5)**2
        K=r*A/10**5
        assert K>0
        return M+(Q(355,113)**2/3-J)/K
    cut=max(map(cap,scores));k=list(map(cap,scores)).index(cut)
    print('Worst case',reps[k],scores[k],str(cut),float(cut))
    print('Uniform bounds',min(s[0] for s in scores),min(s[1] for s in scores))
    print('Exterior mass',str(M),float(M))
    print('Rounded upper',1+cut.numerator*10**8//cut.denominator,'/10^8')
    if not cut < Q(156824512,10**8):raise ValueError("Final upper bound failed")
    if len(scores)!=107:raise ValueError("Unexpected number of tiles")
    print('replay scores',scores)
