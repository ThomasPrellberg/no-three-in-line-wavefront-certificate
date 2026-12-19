"""Replay a terminal modification. Requires the pinned input files or --fetch."""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as Q
from urllib.request import urlopen
import argparse,sys,os,re,subprocess,shlex
import patch,platform

base=Path(__file__).resolve().parent
origin=('https://raw.githubusercontent.com/dualverse-ai/no-three-in-line/'
        'a200c690514e8dbcd07d8a47d8d9a77e4a69cdce/lower-bound-1.5682883/')
cases={2:('f2054573',1445344517,'1.568300330881031'),
       9:('f2045148',1445350203,'1.568306500590451'),
       48:('f2000000',1445362690,'1.568320049862615')}
def certify(log,n,mass):
 assert cases[n][1]==mass
 assert 'PASS tail' in log and f'mass {mass}/921600000\n' in log
 line=Q(re.search(r'^line_ub (\d+/\d+)$',log,re.M)[1])
 tail=Q(re.search(r'remaining 0 K0_accepted_ub 0/1 K1_accepted_ub (\d+/\d+)',log)[1])
 old_a=Q(17279991828882727034256,17280000000000000000000)
 old_b=Q(4423679998341573347235636,4423680000000000000000000)
 assert max(old_a,tail)<old_b<1
 s=Q('1.00000073888263036')
 # Machin's identity and alternating arctangent series.
 def atan(q,count):
  return sum(Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(count))
 pi_lo=16*atan(5,18)-4*atan(239,7)
 assert s*line<2 and s*s*old_b*3<Q(303964,10**6)*pi_lo**2
 assert s*mass/921600000>Q(cases[n][2])
 print('PASS. Applying the original certificate outside the new region gives C98 >', cases[n][2])
def main():
 parser=argparse.ArgumentParser(description=__doc__)
 group=parser.add_mutually_exclusive_group(required=True)
 group.add_argument('--source',type=Path,help='pinned lower-bound-1.5682883 directory')
 group.add_argument('--fetch',action='store_true',help='fetch pinned table, C++ verifier and log from GitHub')
 parser.add_argument('--cells',type=int,choices=cases,default=max(cases))
 parser.add_argument('--threads',type=int,choices=range(1,5),default=4)
 args=parser.parse_args()
 with TemporaryDirectory(prefix='tail98a-') as tmp:
  dest=Path(tmp)
  source=args.source
  if args.fetch:
   source=dest
   for name in patch.SHA:
    dst=dest/name
    dst.parent.mkdir(parents=True,exist_ok=True)
    with urlopen(origin+name,timeout=40) as response:
     dst.write_bytes(response.read())
  mass=patch.build(source,base/(cases[args.cells][0]+'.json'),dest)
  cmd=shlex.split(os.environ.get('CXX','c++'))
  if (sys.platform=='darwin' and platform.machine()=='x86_64' and 'CXX' not in os.environ
      and subprocess.run(['/usr/bin/arch','-arm64','/usr/bin/true'],stderr=subprocess.DEVNULL).returncode==0):
   cmd=['/usr/bin/arch','-arm64','/usr/bin/c++']
  subprocess.run(cmd+['-std=c++20','-O3','-pthread','-ftrapv','tail.cpp','-o','replay'],cwd=dest,check=True)
  args2=[str(dest/'replay'),'changed.dat',str(args.threads),'4','192','4096','--schedule','192,320,640,1472,4096,8192,16384']
  lines=[]
  with subprocess.Popen(args2,cwd=dest,stdout=subprocess.PIPE,text=True) as proc:
   for line in proc.stdout:
    print(line,end='',flush=True)
    lines.append(line)
   assert proc.wait()==0
  certify(''.join(lines),args.cells,mass)
if __name__=='__main__':main()
