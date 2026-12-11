#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <vector>
#include <cmath>
#include <fstream>
#include <iostream>
#include <cassert>
#include <iomanip>
#include <chrono>
using namespace std;
using I=long long; using W=__int128;
constexpr I A=65536, M=A*40, S=100000000, H=10000000;
I h[40][40],phi[41][41];
I fl(I x,I d){assert(d>0);return x/d-(x%d<0);}
I sq(I x){
 W a=W(S)*S*x/M; I b=sqrt((double)a);
 while(W(b)*b>a)--b;
 while(W(b+1)*(b+1)<=a)++b;
 return b;
}
I extra(I x,I y){
 int i=min(x/A,39LL),j=min(y/A,39LL); I u=x-i*A,v=y-j*A;
 return (A-max(u,v))*phi[i][j]+min(u,v)*phi[i+1][j+1]+max(u-v,0LL)*phi[i+1][j]+max(v-u,0LL)*phi[i][j+1];
}
I tangent(I x,I mid){I a=sq(mid);assert(a);W den=W(2)*a*M;return (W(S)*S*x+W(a)*a*M+den-1)/den;}
struct P{I x,y,t;};
P pt(I x,I y){return {x,y,sq(x)+sq(y)+fl(extra(x,y),A)};}
struct Edge{I x,y,u,v,w;};
vector<Edge> es;
// Piecewise linear lower interpolation on the full microgrid of common depth.
I deadline;
P cut(P a,P b){
 I d=max(abs(b.x-a.x),abs(b.y-a.y)),q=b.t-a.t;
 I l=((deadline-a.t)*d+q-1)/q;
 return {a.x+l*((b.x-a.x)/d),a.y+l*((b.y-a.y)/d),0};
}
void front(P a,P b,P c,I w){
 // A nontrivial clip adds the segment from leaving to entering.
 bool A=a.t<=deadline,B=b.t<=deadline,C=c.t<=deadline;
 if(A==B&&B==C)return;
 if(A==B){swap(a,c);swap(A,C);w=-w;}
 else if(A==C){swap(a,b);swap(A,B);w=-w;}
 P p=A?cut(a,b):cut(b,a),q=A?cut(a,c):cut(c,a);
 if(!A)w=-w;
 if(p.x==q.x)return;
 if(p.x>q.x)swap(p,q),w=-w;
 es.push_back({p.x,p.y,q.x,q.y,w});
}
struct Entry{int x,y,w;I lo,hi;};
vector<Entry> mac;
vector<Entry> horiz;
void setup(){
 for(int i=0;i<40;i++)for(int j=0;j<=40;j++){
  int x=i*A,y=j*A;
  I u=pt(x,y).t,v=pt(x+A,y).t;
  int w=(j<40?h[i][j]:0)-(j>0?h[i][j-1]:0);
  if(w)horiz.push_back({x,y,w,min(u,v),sq(x+A)+sq(y)+max(phi[i][j],phi[i+1][j])});
  if(j==40||!h[i][j])continue;
  I lo=min({u,v,pt(x,y+A).t,pt(x+A,y+A).t});
  I hi=sq(x+A)+sq(y+A)+max({phi[i][j],phi[i+1][j],phi[i][j+1],phi[i+1][j+1]});
  mac.push_back({x,y,(int)h[i][j],lo,hi});
 }
}
I grid[1281][1281]; // dyadic layers depth <=5
inline P node(I x,I y){
 I &t=grid[x>>11][y>>11]; if(!t)t=pt(x,y).t;
 return {x,y,t};
}
void gen(int depth){
 assert(depth<=5);
 I d=A>>depth;
 for(auto e:horiz){
  if(e.lo-3>deadline)continue;
  I x=e.x,y=e.y,stop=x+A;
  if(e.hi<=deadline){es.push_back({x,y,stop,y,e.w});continue;}
  P a=node(x,y);
  I begin=-1;
  for(;x<stop;x+=d){
   P b=node(x+d,y);
   if(a.t<=deadline&&begin<0)begin=x;
   if(a.t<=deadline&&b.t>deadline){
    I r=cut(a,b).x;if(r>begin)es.push_back({begin,y,r,y,e.w});begin=-1;
   }else if(a.t>deadline&&b.t<=deadline)begin=cut(b,a).x;
   a=b;
  }
  if(begin>=0&&stop>begin)es.push_back({begin,y,stop,y,e.w});
 }
 for(auto e:mac)if(e.lo-3<=deadline&&e.hi>deadline){
  for(I x=e.x;x<e.x+A;x+=d){
   P a=node(x,e.y),b=node(x+d,e.y);
   for(I y=e.y;y<e.y+A;y+=d){
    P c=node(x+d,y+d),z=node(x,y+d);
    front(a,b,c,e.w); front(a,c,z,e.w);a=z;b=c;
   }
  }
 }
}
int N;
vector<I> diff;
vector<I> recip[2];
void horiz_piece(I a,I b,I f,I w,int e){
 if(!f){ // for nonzero slopes the only crossing can be at the split point
   if(a>=0){int l=(e==0&&w<0);diff[l]+=w*(b-a);}
   else if(!e&&w>0){diff[0]+=w*(b-a);diff[1]-=w*(b-a);}
   return;
 }
 I lo=(w<0);
 I F=N*f;
 bool L=F+e*a>=lo,R=F+e*b>=lo;
 if(L&&F+(N-1+e)*a>=lo){diff[0]+=w*(b-a);return;}
 if(!R&&F+(N-1+e)*b<lo)return;
 auto knot=[&](I x)->int{
  if(!x)return N;
  I k=x>0?-fl(F-lo,x):fl(F-lo,-x)+1;
  return clamp(k-e,0LL,I(N));
 };
 int i=knot(a),j=knot(b);
 int l=min(i,j),r=max(i,j);
 // For a,b>=0, first empty, then partial, then full.
 // For a,b<=0, first full, then partial, then empty.
 if(a>=0){
   diff[r]+=w*(b-a);
 }else{
   diff[0]+=w*(b-a);diff[l]-=w*(b-a);
 }
 if(l<r){
  assert(l+e>0);
  diff[l]+=w*b;diff[r]-=w*b;
  recip[e][l]+=f*w;recip[e][r]-=f*w;
 }
}
I frac(I s,I d){
 I q=s/d, r=s%d; return N*q+(r>0?(N*r+d-1)/d:(N*r)/d);
}
void piece(I a,I b,I dx,I dy,I f,I g,I w,int e){
 // endpoints relative to launch abscissa, f,g already include vertical N factor
 if(a==b)return;
 assert(a>=0||b<=0);
 int cuts[4]={0,N,N,N};
 auto knot=[&](I x,I y)->int{
  if(!x)return N;
  I p=x*dx;
  // sign f>=0 for w positive, f>0 otherwise
  I k=p>0?-fl(y-(w<0),p):fl(y-(w<0),-p)+1;
  return clamp(k-e,0LL,I(N));
 };
 cuts[2]=knot(a,f);cuts[3]=knot(b,g);sort(cuts,cuts+4);
 for(int i=0;i<3;++i){
  int l=cuts[i],r=cuts[i+1];if(l==r)continue;
  I F=f+(l+e)*a*dx,G=g+(l+e)*b*dx;
  bool L=F>=(w<0),R=G>=(w<0);
  if(L&&R){diff[l]+=w*(b-a);diff[r]-=w*(b-a);}
  else if(L||R){
   I z=L?F:G,incr=(L?a:b)*dx,den=(l+e)*dx-N*dy;
   I last=0;
   for(int k=l;k<r;++k,z+=incr,den+=dx){
    assert(den&&z>=0);
    I D=abs(den),val=(z+(w>0?D-1:0))/D;
    assert(val>=0&&val<=b-a);
    diff[k]+=(val-last)*w;last=val;
   }
   diff[r]-=last*w;
  }
 }
}
W chart(I X,I Y,I d,bool reflect){
 diff.assign(N+1,0);recip[0].assign(N+1,0);recip[1].assign(N+1,0);
 if(reflect)Y=M-Y-d;
 for(auto [x,y,u,v,w]:es){
  if(reflect)y=M-y,v=M-v,w=-w;
  I D=X+(w<0?d:0),B=Y+(w>0?d:0);
  I dx=u-x,dy=v-y;
  I a=x-D,b=u-D,f=N*(B-y)*dx,g=N*(B-v)*dx;
  if(!dy){
   if(a<0&&b>0){horiz_piece(a,0,B-y,w,w<0);horiz_piece(0,b,B-y,w,w>0);}
   else horiz_piece(a,b,B-y,w,(a>=0)==(w>0));
   continue;
  }
  if(a<0&&b>0){
   I m=f+N*dy*a;
   piece(a,0,dx,dy,f,m,w,w<0);piece(0,b,dx,dy,m,g,w,w>0);
  }else piece(a,b,dx,dy,f,g,w,(a>=0)==(w>0));
 }
 I sum=0;W ans=0;
 I s0=0,s1=0;
 for(int i=0;i<N;++i){sum+=diff[i];s0+=recip[0][i];s1+=recip[1][i];
   I z=sum+(i?frac(s0,i):0)+frac(s1,i+1);assert(z>=0&&z<100*M*H);ans+=W(z)*z;}
 return ans;
}
W check(I x,I y,I d,int depth){
 assert(d>=2&&d<=A&&A%d==0&&x%d==0&&y%d==0&&x>=0&&y>=0&&x<=M-d&&y<=M-d);
 deadline=-100*S;
 for(I u:{x,x+d})for(I v:{y,y+d})deadline=max(deadline,tangent(u,x+d/2)+tangent(v,y+d/2)-fl(-extra(u,v),A));
 es.clear();
 gen(depth);
 assert(es.size()<=14000);
 W sum=chart(x,y,d,0)+chart(x,y,d,1)+chart(y,x,d,0)+chart(y,x,d,1);
 return sum;
}
W denom(){return W(N)*M*M*H*H;}
bool pass(W sum){return sum<=denom()/100000*328986;}
void single(I x,I y,I d,int depth){
 W sum=check(x,y,d,depth),den=denom();
 cout<<x<<' '<<y<<' '<<d<<' '<<N<<' '<<depth<<' '<<deadline<<' '<<es.size()<<' '<<setprecision(13)<<double(sum)/double(den)<<' '<<pass(sum)<<'\n';
}
I calls[16],leaves[16],area=0,missed=0;
W peak=0;
void recurse(I x,I y,I d,int l){
 N=clamp(int(2097152/d),128,65536);
 int depth= (d>=2048 ? 1 : d>=256 ? 2 : d>=64 ? 3 : d>=16 ? 4 : 5);
 ++calls[l];
 W s=check(x,y,d,depth);
 if(pass(s)){area+=d*d;leaves[l]++;peak=max(peak,s*(65536/N));return;}
 if(d==2){missed+=d*d;cerr<<"unresolved "<<x<<" "<<y<<" "<<d<<' '<<double(s)/double(denom())<<'\n';return;}
 for(int i=0;i<2;++i)for(int j=0;j<2;++j)recurse(x+i*d/2,y+j*d/2,d/2,l+1);
}
int main(int argc,char **argv){
 ifstream a("h.in"),b("t.in");
 for(auto &r:h)for(I &v:r){a>>v;assert(a&&0<=v&&v<=6*H);}
 for(auto &r:phi)for(I &v:r){b>>v;assert(b&&v>-10*S&&v<10*S);}
 for(int i=0;i<=40;i++)for(int j=0;j<=40;j++){assert(phi[i][j]==phi[j][i]);if(i<40&&j<40)assert(h[i][j]==h[j][i]);}
 setup();
 if(argc==4){
  I x=stoll(argv[1]),y=stoll(argv[2]),d=stoll(argv[3]);assert(x>=0&&x<M&&y>=0&&y<M&&h[x/A][y/A]>0);
  recurse(x,y,d,0);
  assert(area+missed==d*d);
  N=65536;
  cout<<x<<" "<<y<<" "<<d<<" "<<area<<" "<<missed<<" "<<setprecision(13)<<double(peak)/double(denom());
  for(int i=0;i<16&&calls[i];i++)cout<<" "<<calls[i]<<"/"<<leaves[i];
  cout<<endl;return 0;
 }
 int depth;I x,y,d;
 while(cin>>x>>y>>d>>N>>depth){assert(N>0&&N<=65536&&depth>=0&&depth<=5);single(x,y,d,depth);}
}
