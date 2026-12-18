from opt import *
from pathlib import Path
def gen(den=2):
 x=np.array([r[-1] for r in V.load_patch(src/'lp32.json')[1]],float)/1.e5
 q=points(den)
 Y=call(x,q);A=Y[:,1:]; b=1.-Y[:,0]+A@x
 r=linprog(-count(),A*1e4,b*1e4,bounds=(0,None),method='highs')
 print('samples',len(q),'total',-r.fun,'M',mass(r.x))
 z=-r.ineqlin.marginals*1e4
 keep=[(int(k),int(round((p-pos()[k,0])*den)),int(round((t-pos()[k,1])*den)),int(round(w*1.e6))) for (k,p,t,c,d),w in zip(q,z) if w>1e-7]
 print(len(keep), np.min(z@A/count()),np.max(z@A/count()),z@b)
 print('base',mass(np.zeros(len(loc))),'gap scaled',(mass(r.x)-mass(x))*1e6)
 Path('dual'+str(den)+'.json').write_text(json.dumps(dict(den=den,samples=keep)))
if __name__=='__main__':
 gen(8)
