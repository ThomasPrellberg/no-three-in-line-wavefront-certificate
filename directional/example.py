"""A limiting test at the north-east corner of representative square 20."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
import dual as A
from fractions import Fraction as F
from collections import defaultdict
import json
data=json.loads(A.read('stripe.json'))
rows=data['groups']; k=20
A.require(rows[k]==[91,91,3,4,95337] and data['orientation'][k]==2)
x,y=A.origin(rows[k]); x+=A.d;y+=A.d
A.require((x,y)==(2916*A.d,2917*A.d))
for last in [k-1,k]:
    C=defaultdict(int,A.base)
    for j,row in enumerate(rows):
        i,l,a,b,e=row
        A.add(C,row,e*10**8 if j<=last else -A.T[1+i*A.N+l]*100000073)
    values=[A.chart(C,{},x,y,f,r,[],[]) for f in range(2) for r in range(2)]
    L,H=map(sum,zip(*values))
    norm=F(3*A.s**2,(A.L*A.U)**2*A.W)
    low=norm*L/F(3141592653589794,10**15)**2
    high=norm*H/F(3141592653589793,10**15)**2
    A.require((last<k and high<1) or (last==k and low>1))
    print('through group',last,'bounds in 1/10^13 units',low*10**13//1,-(-high*10**13//1))
