// Exact moving-prefix checker. Compile with -O3 -ftrapv -std=c++17.
// All coordinates are integers in units 1/L, all heights in units 1/U.
#include <algorithm>
#include <array>
#include <iostream>
#include <string>
#include <utility>
#include <vector>
#include <map>
#include <cstdint>
#include <stdexcept>
using namespace std;
using Z=__int128;
using I=int64_t;
constexpr int D=16384,L=3072*D;
constexpr Z U=10000000000000LL, F=Z(1)<<54, Q=Z(1)<<40;
void need(bool t){if(!t)throw runtime_error("failed invariant");}
Z times(Z a,Z b){ Z c; need(!__builtin_mul_overflow(a,b,&c));return c; }
Z plusZ(Z a,Z b){Z c;need(!__builtin_add_overflow(a,b,&c));return c;}
Z ceilq(Z x,Z y){need(y>0);return x/y+(x%y>0);}
string dec(Z x){need(x>=0);if(x<10)return string(1,'0'+int(x));return dec(x/10)+char('0'+int(x%10));}
// Lower and upper bounds for F*log(n/d). First reduce to 1 <= n/d <= 2.
pair<Z,Z> smalllog(Z n,Z d){
  need(d>0&&d<=n&&n<=2*d); Z w=n-d,e=n+d;
  Z v=F*w/e, z=0;int j=0;
  // At the j-th power, 0 <= F*(w/e)^(2j+1)-v < (1+1/3)/(1-1/9) < 2.
  for(;v>0;++j){
    z+=v/(2*j+1);
    v=times(times(v,w)/e,w)/e;
  }
  // Each term has lost <3 units. Tail from v=0 has size < 2/(1-1/9).
  return {2*z,2*z+6*j+5};
}
pair<Z,Z> logs(Z n,Z d){
  int k=0;while(n>2*d){k++;d*=2;}
  static auto two=smalllog(2,1);
  auto x=smalllog(n,d);
  return {x.first+k*two.first,x.second+k*two.second};
}
// Integrate (A+B/m)^2 / (LU)^2 on [p/q,s/t]. A+B/m is nonnegative.
// The returned upper bound has unit 2^(-102) = 1/(F*2^48).
Z piece(Z A,Z B,I p,I q,I s,I t){
  I w=s*q-p*t;need(w>0);
  Z a=ceilq(times(A,Q),L*U), b=ceilq(times(B,Q),L*U);
  // Round the three polynomial coefficients up from 80 to 48 fractional bits.
  Z den=Z(1)<<32;
  Z aa=ceilq(times(a,a),den);
  Z z=times(aa,ceilq(F*w,q*t));
  if(!b)return z;
  need(p>0);
  Z bb=ceilq(times(b,b),den),ab=ceilq(times(2*a,b),den);
  auto h=logs(s*q,t*p);
  z=plusZ(z,times(bb,ceilq(F*w,p*s)));
  z=plusZ(z,times(ab,ab<0?h.first:h.second));
  need(z>=0);
  return z;
}
struct Corner{int x,y;I h;};
struct Event{I p,q;Z a,b;bool operator<(const Event& r) const{return p*r.q<r.p*q;}};
// x=-1 denotes the pivot x-coordinate, y=-2 denotes its y-coordinate.
// Either variable can appear on either axis through transposition.
int at(int v,int x,int y){return v==-1?x:v==-2?y:v;}
Z chart(const vector<Corner>& C,int px,int py,int cx,int cy,bool flip,bool swapxy){
  Z a=0,b=0; vector<Event>E; E.reserve(C.size());
  for(auto h:C){
    I c=flip?-h.h:h.h;
    int x=c<0?cx:px,y=c<0?cy:py;
    int dx=at(h.x,x,y)-x,dy=y-at(h.y,x,y);
    int da=at(h.x,px,py)-px,db=py-at(h.y,px,py);
    if(flip){dy=-dy;db=-db;}
    if(swapxy){swap(dx,dy);swap(da,db);dx=-dx;dy=-dy;da=-da;db=-db;}
    Z u=Z(c)*da,v=Z(c)*db;
    if(!dy)need(!db);
    if(dy>0||(!dy&&dx>0)){a+=u;b+=v;}
    if(I(dy)*(dx+dy)<0)E.push_back({abs(dy),abs(dx),dx>0?u:-u,dx>0?v:-v});
  }
  need(!b);
  sort(E.begin(),E.end()); Z total=0;I p=0,q=1;
  for(auto& e:E){
    if(p*e.q!=q*e.p){total=plusZ(total,piece(a,b,p,q,e.p,e.q));p=e.p;q=e.q;}
    a+=e.a;b+=e.b;
  }
  return plusZ(total,piece(a,b,p,q,1,1));
}
struct Box{int x,y,d;};
Z upper(const vector<Corner>& C,Box B){
  Z r=0;
  for(int i:{0,1})for(int j:{0,1}){
    Z z=0;
    for(bool f:{false,true})for(bool sw:{false,true})
      z=plusZ(z,chart(C,B.x+i*B.d,B.y+j*B.d,B.x+B.d/2,B.y+B.d/2,f,sw));
    r=max(r,z);
  }
  return r;
}
// The Python driver provides the integer table, one witness and floor(2^102*pi_lo^2/(3*s^2)).
int main(int argc,char**argv){
  need(argc==3); int begin=stoi(argv[1]),step=stoi(argv[2]);
  need(0<=begin&&begin<step);
  string bound;cin>>bound;Z threshold=0;
  for(char c:bound){need('0'<=c&&c<='9');threshold=plusZ(times(10,threshold),c-'0');}
  map<pair<int,int>,I>base;
  auto rect=[](auto& C,int x,int r,int y,int u,I c){
    C[{x,y}]-=c;C[{r,u}]-=c;C[{x,u}]+=c;C[{r,y}]+=c;
  };
  for(int i=0;i<96;i++)for(int j=0;j<96;j++){
    I h;cin>>h;need(cin&&0<=h&&h<1000000);
    rect(base,i*32*D,(i+1)*32*D,j*32*D,(j+1)*32*D,h*100000073);
  }
  int n;cin>>n;need(n==107);
  vector<array<I,4>> rows;
  for(int i=0;i<n;i++){
    int x,y,o;I h,r;cin>>x>>y>>o>>h>>r;
    need(cin&&0<=x&&x<3072&&0<=y&&y<3072&&0<=o&&o<4);
    need(0<=h&&h<10*U&&0<r&&r<10*U);
    x*=D;y*=D;rows.push_back({x,y,o,h});
    rect(base,x,x+D,y,y+D,-r);
    if(x!=y)rect(base,y,y+D,x,x+D,-r);
  }
  for(int i=0;i<n;i++){
    auto [x,y,o,h]=rows[i];
    if(h>0&&i%step==begin){
      auto R=base;
      int l=o==0?-1:x,r=o==1?-1:x+D,d=o==2?-2:y,u=o==3?-2:y+D;
      rect(R,l,r,d,u,h);
      if(x!=y)rect(R,d,u,l,r,h);
      vector<Corner>C;
      for(auto& t:R)if(t.second)C.push_back({t.first.first,t.first.second,t.second});
      vector<Box> boxes={{int(x),int(y),D}};Z worst=0;int count=0,leaves=0,maxd=1;
      while(!boxes.empty()){
        auto q=boxes.back();boxes.pop_back();count++;
        auto v=upper(C,q);
        if(v<=threshold){worst=max(worst,v);leaves++;maxd=max(maxd,D/q.d);continue;}
        if(q.d<=2){cerr<<"Failed at group "<<i<<" box "<<q.x<<" "<<q.y<<" upper "<<dec(v)<<endl;return 1;}
        for(int a:{0,1})for(int b:{0,1})boxes.push_back({q.x+a*q.d/2,q.y+b*q.d/2,q.d/2});
      }
      cout<<i<<" "<<count<<" "<<leaves<<" "<<maxd<<" "<<dec(worst)<<endl;
    }
    rect(base,x,x+D,y,y+D,h);
    if(x!=y)rect(base,y,y+D,x,x+D,h);
  }
}
