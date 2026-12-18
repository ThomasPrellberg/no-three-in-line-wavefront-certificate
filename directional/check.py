#!/usr/bin/env python3
"""Verify a patch using Tiruviluamala's unchanged checker. Python 3.10+."""
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import sys
import importlib.util
from time import monotonic
HERE=Path(__file__).resolve().parent
W=Q(5138394507158319342854954111787,3276800000000000000000000000000)
def need(test,msg):
    if not test:raise ValueError(msg)
def original(filename,expected):
    path=HERE/filename
    need(sha256(path.read_bytes()).hexdigest()==expected,filename+' hash mismatch')
    return path
spec=importlib.util.spec_from_file_location('pinned_v',original('verify_c98a.py','ef25dc3b91439a6c47fd0a6aff1c8444b424e0774da0801da4206fb888aa5d62'))
v=importlib.util.module_from_spec(spec)
sys.modules['pinned_v']=v
spec.loader.exec_module(v)
def run(src='two',workers=4):
    t=monotonic()
    pi,_=v.machin_pi_bounds()
    h=v.load_table(HERE/'v96_c98a_record.dat')
    G,g=v.load_patch(original('patch_c98a.json','76071215b503184ed512ef6fcecb8a8cee2a5b33522ae79211f0752ecb028d8e'))
    if src=='two':
        out=[(*r[:4], (17*r[-1]//10 if i<28 else 24*r[-1]//25)) for i,r in enumerate(g)]
    else:
        g2,out=v.load_patch(HERE/src)
        need(G==g2 and [r[:4] for r in out]==[r[:4] for r in g],'Order or support changed')
    count=v.validate_patch_structure(G,out)
    s=v.S_SCALE
    _,ext=v.verify_exterior(pi,s)
    glob,near,emax,tail,A=v.check_line_loads(h,out,s)
    esum=sum((1 if a==b and i==j else 2)*e for a,b,i,j,e in out)
    M=s*(v.LAM*Q(sum(map(sum,h)),(v.N)**2*10**5)+Q(esum,(v.N*G)**2*10**5))
    print(f'patch {src}, G={G}, {count} squares, {len(out)} groups')
    print('exterior coefficient',v.fmt_frac(ext,18),'s*A',v.fmt_frac(s*A,14),'max excess',emax)
    print('esum',esum,'mass',M,v.fmt_frac(M,18),'gain over #1037',v.fmt_frac(M-W,18),flush=True)
    need(M>W,'no improvement')
    with ProcessPoolExecutor(max_workers=workers,initializer=v.init_worker,initargs=(h,out,G,pi**2,1/s**2)) as ex:
        vals=list(ex.map(v.check_group,range(len(out))))
    for k,r,n,ok in vals:
        need(ok and r*s*s<1,f'group {k} failed {v.fmt_frac(r*s*s,14)}')
    r,k=max((r*s*s,k) for k,r,n,ok in vals)
    print('max patch coefficient',v.fmt_frac(r,18),'group (zero based)',k,'boxes',sum(n for k,r,n,ok in vals))
    print('PASS, elapsed seconds',round(monotonic()-t,1))
if __name__=='__main__':
    run(*sys.argv[1:2])
