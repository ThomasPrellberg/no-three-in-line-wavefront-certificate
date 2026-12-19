from pathlib import Path
from hashlib import sha256
import json,sys
TABLE='m85_p17_cert_final_96.dat'
CPP='m83_verify_int128.cpp'
LOG='replays/h4_ubsan_32t_replay.log'
SHA={TABLE:'127c4572142f9c31c8d2f7108703abc0988fb321e1c0295275a39b2cf9283e3b',
     CPP:'27e51d1f164eae279a32493dc6ded58fabad8945cc5d5dab96599760c8e8c42a',
     LOG:'ee3dc8968e49e2efc83ae7b57c9388fee0e8b12df9811b468d7e31c3bb3413e0'}
if not __debug__: raise RuntimeError("Please run without -O")
def build(folder,patch,out):
 def get(name):
  data=(Path(folder)/name).read_bytes()
  assert sha256(data).hexdigest()==SHA[name],name
  return data.decode()
 log=get(LOG)
 assert 'remaining 0 K0_accepted_ub 17279991828882727034256/17280000000000000000000 K1_accepted_ub 4423679998341573347235636/4423680000000000000000000' in log and 'PASS lattice' in log
 data=list(map(int,get(TABLE).split()))
 assert data[:7]==[96,17,1,4,1,100000,1000000] and len(data)==7+2*96**2+97**2
 a=7+96**2;b=a+96**2
 t=data[b:]
 changes=json.loads(Path(patch).read_text())
 seen=set()
 cut=max(t)
 for x,y,dh in changes:
  assert 0<=x<=y<96 and type(dh)==int and dh and (x,y) not in seen
  seen.add((x,y))
  for i,j in {(x,y),(y,x)}:
   data[a+96*i+j]+=dh
   cut=min(cut,*(t[97*(i+u)+j+v] for u in (0,1) for v in (0,1)))
 assert min(data[a:b])>=0 and seen
 mass=sum(data[7:b])
 print('Changes',len(seen),'independent,',sum(1+(i!=j) for i,j in seen),'total. Cut',cut,'mass numerator',mass,flush=True)
 text=' '.join(map(str,data[:7]))+'\n'
 for z,step in [(data[7:b],96),(t,97)]:
  text+=''.join(' '.join(map(str,z[i:i+step]))+'\n' for i in range(0,len(z),step))
 (out/'changed.dat').write_text(text)
 src=get(CPP)
 for before,after in [
   ('int mask=F.seeds ? 3 : 2;\n        I total_roots','int mask=2;\n        I total_roots'),
   ('state.jobs.push_back({x,y,u,mask});',f'if (maximum(F.get(x,y,u,d).t) > I({cut})*d) state.jobs.push_back({{x,y,u,mask}});'),
   ('bool pass=r.num<r.den;', 'bool pass=r.num*1000000000LL < r.den*999999999LL;'),
   ('PASS lattice','PASS tail')]:
  assert src.count(before)==1, before
  src=src.replace(before,after)
 (out/'tail.cpp').write_text(src)
 return mass
if __name__=='__main__':build(sys.argv[1],sys.argv[2],Path.cwd())
