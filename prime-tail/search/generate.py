from pathlib import Path
orig=Path('m85_p17_cert_final_96.dat')
raw=list(map(int,orig.read_text().split()))
def write(changes,name='test.dat'):
 data=raw.copy();cut=3000000;delta=0
 for (x,y),change in changes.items():
  if not change:continue
  assert x<=y
  for i,j in set(((x,y),(y,x))):
   data[7+96**2+i*96+j]+=int(change)
   delta+=int(change)
   cut=min([cut]+[data[7+2*96**2+(i+a)*97+j+b] for a in (0,1)for b in (0,1)])
 Path(name).write_text(' '.join(map(str,data[:7]))+'\n'+' '.join(map(str,data[7:]))+'\n')
 print(name,cut,delta,(1445334499+delta)/921600000*1.00000073888263036,flush=True)
 return cut
