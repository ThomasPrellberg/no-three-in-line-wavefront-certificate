"""Exact verification of the single-direction sweep in each of 107 groups.
Use python3 -I checkstripe.py [stripe.json [3]]. Requires the unchanged
verify_c98a.py, patch_c98a.json and v96_c98a_record.dat from #1074.
"""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json, sys
from time import monotonic
HERE=Path(__file__).resolve().parent
INPUT=HERE if (HERE/'verify_c98a.py').is_file() else HERE.parent
W=Q(5138394507158319342854954111787,3276800000000000000000000000000)
def need(ok,msg):
    if not ok:raise ValueError(msg)
def original(name,digest):
    path=INPUT/name
    need(sha256(path.read_bytes()).hexdigest()==digest,name+' digest mismatch')
    return path
original('verify_c98a.py','ef25dc3b91439a6c47fd0a6aff1c8444b424e0774da0801da4206fb888aa5d62')
sys.path.insert(0,str(INPUT))
import verify_c98a as v

def init(h,groups,G,pi,orient):
    global T
    T=orient
    v.init_worker(h,groups,G,pi**2,1/v.S_SCALE**2)
def verify(k):
    # All earlier groups included at full height. All later groups omitted.
    rects=list(v._W_BASE)
    for j,(ci,cj,a,b,e) in enumerate(v._W_GROUPS):
        weight=e*10**8 if j<=k else -v._W_H[ci][cj]*100000073
        rects.append(v.sub_rect(ci,cj,a,b,v._W_G)+(weight,))
        if (ci,a)!=(cj,b):
            rects.append(v.sub_rect(cj,ci,b,a,v._W_G)+(weight,))
    ci,cj,a,b,e=v._W_GROUPS[k]
    X,U,Y,V=v.sub_rect(ci,cj,a,b,v._W_G)
    # The interior of the current group to the unvisited side of each box is absent.
    cache={}
    todo=[(X,U,Y,V)]
    worst=Q(0)
    count=0
    while todo:
        l,r,d,u=todo.pop()
        hole=((X,l,Y,V),(r,U,Y,V),(X,U,Y,d),(X,U,u,V))[T[k]]
        if hole not in cache:
            x0,x1,y0,y1=hole
            correction=[]
            if x0<x1 and y0<y1:
                w=-v._W_H[ci][cj]*100000073-e*10**8
                correction.append(hole+(w,))
                if (ci,a)!=(cj,b):
                    correction.append((y0,y1,x0,x1,w))
            cache[hole]=[v.corners_of_rects(v.chart_rects(rects+correction,i)) for i in range(4)]
        z,f=v.box_bound_int(cache[hole],l,r,d,u,diag=False)
        risk=Q(3*z,(v.SIDE*v.SC*f)**2)*v.S_SCALE**2/v._W_PI_LO_SQ
        count+=1
        if risk<1:
            worst=max(worst,risk)
            continue
        need(r-l>1,f'group {k} fails: {v.fmt_frac(risk,14)}')
        a0,b0=(l+r)//2,(d+u)//2
        todo.extend((w,z,p,q) for w,z in ((l,a0),(a0,r)) for p,q in ((d,b0),(b0,u)))
    return worst,k,count
def run(src='stripe.json',workers='3'):
    start=monotonic()
    h=v.load_table(INPUT/'v96_c98a_record.dat')
    G,g=v.load_patch(original('patch_c98a.json','76071215b503184ed512ef6fcecb8a8cee2a5b33522ae79211f0752ecb028d8e'))
    data=json.loads((HERE/src).read_text())
    out=data['groups']
    T=data['orientation']
    need(G==data['G'] and [tuple(r[:4]) for r in out]==[r[:4] for r in g],'support changed')
    need(len(T)==len(out) and all(t in range(4) for t in T),'orientation')
    need(all(len(r)==5 and all(type(x)==int for x in r) for r in out),'format')
    cells=v.validate_patch_structure(G,out)
    pi,_=v.machin_pi_bounds()
    s=v.S_SCALE
    _,ext=v.verify_exterior(pi,s)
    glob,near,emax,tail,A=v.check_line_loads(h,out,s)
    esum=sum((1 if a==b and i==j else 2)*e for a,b,i,j,e in out)
    M=s*(v.LAM*Q(sum(map(sum,h)),v.N**2*10**5)+Q(esum,(v.N*G)**2*10**5))
    print(f'G={G}, {cells} squares, {len(out)} groups')
    print('exterior',v.fmt_frac(ext,18),'s*A',v.fmt_frac(s*A,14),'emax',emax)
    print('esum',esum,'mass',M,v.fmt_frac(M,18),'gain over #1037',v.fmt_frac(M-W,18),flush=True)
    need(M>W,'no improvement')
    results=[]
    with ProcessPoolExecutor(max_workers=int(workers),initializer=init,initargs=(h,out,G,pi,T)) as ex:
        for result in ex.map(verify,range(len(out))):
            results.append(result)
            if len(results)%20==0:print('verified',len(results),'elapsed',round(monotonic()-start,2),flush=True)
    r,k,_=max(results)
    print('max coefficient',v.fmt_frac(r,18),'group',k,'boxes',sum(c for r,k,c in results))
    print('PASS',round(monotonic()-start,1),'seconds')
if __name__=='__main__':run(*sys.argv[1:])
