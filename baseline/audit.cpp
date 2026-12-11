#define main ignored_original_main
#include "release.cpp"
#undef main
#include <map>
#include <tuple>
#include <random>
using namespace std;
// Exact reference signed step field by polygon clipping and all internal sides.
using Key=tuple<I,I,I,I>;
map<Key,I> jumps;
void storeEdge(P a,P b,I w){
 if(a.x==b.x)return;
 if(a.x>b.x)swap(a,b),w=-w;
 if(a.y==b.y){
  jumps[{a.x,a.y,0,0}]+=w;jumps[{b.x,b.y,0,0}]-=w;
 }else jumps[{a.x,a.y,b.x,b.y}]+=w;
}
void slow(P a,P b,P c,I w){
 P p[]={a,b,c,a},v[6];int n=0;
 for(int i=0;i<3;++i){
  P u=p[i],z=p[i+1];bool f=u.t<=deadline,g=z.t<=deadline;
  if(f)v[n++]=u;
  if(f!=g)v[n++]=f?cut(u,z):cut(z,u);
 }
 for(int i=0;i<n;i++)storeEdge(v[i],v[(i+1)%n],w);
}
void test(int dep){
 es.clear();gen(dep);jumps.clear();I d=A>>dep;
 for(auto e:es)storeEdge({e.x,e.y,0},{e.u,e.v,0},-e.w);
 for(I x=0;x<M;x+=d)for(I y=0;y<M;y+=d){
  P a=node(x,y),b=node(x+d,y),c=node(x+d,y+d),z=node(x,y+d);
  I w=h[x/A][y/A];
  slow(a,b,c,w);slow(a,c,z,w);
 }
 for(auto e:jumps)assert(!e.second);
}
void horizontal(){
 for(N=1;N<=20;++N)for(int i=-10;i<10;++i)for(int j=i+1;j<=10;++j)if(i*j>=0)
  for(int f=-11;f<=11;++f)for(int e:{0,1})for(int w:{-123,345}){
   diff.assign(N+1,0);recip[0].assign(N+1,0);recip[1].assign(N+1,0);
   horiz_piece(i,j,f,w,e);I u=0,v=0;
   for(int k=0;k<N;k++){
    I d=k+e;u+=diff[k];v+=recip[e][k];
    assert(d||!v);
    I len=d?clamp(j*d+N*f,0LL,(j-i)*d):((f>0||(!f&&w>0))?(j-i):0);
    I val=-fl(-w*len,max(1LL,d));
    assert(val==u+(d?frac(v,d):0));
   }
 }
}
int main(){
 ifstream a("h.in"),b("t.in");
 for(auto&r:h)for(auto&v:r)a>>v;
 for(auto&r:phi)for(auto&v:r)b>>v;
 setup();horizontal();cout<<"horizontal pass"<<endl;
 mt19937 rng(1549);
 for(int i=0;i<70;++i){
  deadline=pt((rng()%41)*A,(rng()%41)*A).t+i%7-3;
  test(i%3);
 }
 for(int i=0;i<3;++i){deadline=S+i*35123982;test(3);}
 cout<<"73 full uniform-grid clipping tests passed"<<endl;
}
