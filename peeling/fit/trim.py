import explore as E,json,numpy as np
E.load('../zoom.json')
doc=json.load(open('../zoom.json'))
zero=doc['zero']
x=E.x0.copy();x[zero]=-E.rho[zero]
q=[[4*69+E.T[69],2913.,2913.+t,2913.,2913.+t] for t in np.linspace(.85,1.,301)]
Y=E.call(x,q)
score=Y[:,1:].min(axis=0)/E.W
score[x+E.rho<.1]=0
j=np.argmax(score); print('selected',j,score[j], 'peak',Y[:,0].max(), 'top candidates',[(i,score[i]) for i in np.argsort(-score)[:4]],flush=True)
m=min(int(3100/E.W[j]),int(np.ceil(2.5e-6/(score[j]*E.W[j])*1e5)))
doc['groups'][j][-1]-=m
x[j]-=m/1e5
Y=E.call(x,q)
print('adjusted',m,'new risk',Y[:,0].max(),'mass',E.mass(x),flush=True)
E.Path('../trim-candidate.json').write_text(json.dumps(doc,separators=(',',':'))+'\n')
