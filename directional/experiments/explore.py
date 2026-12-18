from opt import *
def boxes(d=1,loc=loc,G=G,which=None):
 if which is None: which=range(len(loc))
 return [(k,i,j,d) for k in which for i in range(d) for j in range(d) if loc[k,0]!=loc[k,1] or loc[k,2]!=loc[k,3] or i<=j]
def sub(b,loc=loc):
 k,i,j,d=b
 return [(k,i*2+r,j*2+t,d*2) for r in range(2) for t in range(2) if loc[k,0]!=loc[k,1] or loc[k,2]!=loc[k,3] or i*2+r<=j*2+t]
def queries(B,loc=loc,G=G):
 P=pos(loc,G)
 return [(k,P[k,0]+(i+r)/d,P[k,1]+(j+t)/d,P[k,0]+(i+.5)/d,P[k,1]+(j+.5)/d) for k,i,j,d in B for r in range(2) for t in range(2)]
def tree(x,maxd=8,margin=0,loc=loc,G=G,which=None):
 B=boxes(1,loc,G,which); fails=[];checks=0;failq=[];M=np.zeros(len(x));done=[]
 while B:
  q=queries(B,loc,G)
  Y=call(x,q,loc,G)
  risk=Y[:,0].reshape(-1,4)
  new=[]
  for n,(b,r) in enumerate(zip(B,risk)):
   checks+=1
   if r.max()>=1-margin and b[-1]<maxd:new.extend(sub(b,loc))
   else:
    k=b[0]; M[k]=max(M[k],r.max());done.append(b)
    if r.max()>=1-margin:
     fails.append((b,round((r.max()-1)*1e6,3)))
     failq+=q[4*n:4*n+4]
  B=new
 return M,checks,fails,failq,done
def save(x,name,loc=loc,G=G):
 groups=np.c_[loc,np.rint(x*1e5)].astype(int).tolist()
 with open(name+'.json','w') as f:
  json.dump(dict(G=G,groups=groups),f)
