from explore import *
def cut(X=None,x=h0,margin=4e-6,depth=8,loc=loc,G=G,cap=3,name='best',anchors=2,step=.00001):
 if X is None:X=np.eye(len(loc))
 n=len(x)
 q=points(anchors,loc=loc,G=G)
 A=[];b=[]; cnt=count(loc)
 for it in range(20):
  q=sorted(set(q))
  Y=call(x,q,loc,G)
  A.append(Y[:,1:]);b.append((1.-margin)-Y[:,0]+Y[:,1:]@x)
  r=linprog(-cnt@X,np.vstack(A)@X*1e5,np.concatenate(b)*1e5,bounds=(step,cap),method='highs')
  if not r.success:print(r.message);break
  u=X@r.x
  x=np.maximum(1e-5,np.floor(u/step+1.e-7)*step)
  M,nbox,fail,q,_=tree(x,depth,margin*.65,loc,G)
  print('iteration',it,'sum',round(cnt@x,6),'M',round(mass(x,loc,G),13),'max',round(max(M),9),'boxes',nbox,'failed',len(fail),[f[0] for f in fail[:3]],r.x if X.shape[1]<8 else '')
  save(x,name+'-temp',loc,G)
  if not fail:
   save(x,name,loc,G)
   break
  if it and it%5==0: print('tangent cap',round(mass(u,loc,G),13))
 return x
if __name__=='__main__':
 cut(margin=5e-6,depth=8,anchors=1,step=.001,name='lp32')
