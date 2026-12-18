// Numerical four-chart slope integration and first derivatives.
// All calls from search.py have p == cent, giving the actual chord at p.
// Each derivative refers to a whole group (including mirrors) except
// the current group, where only the arriving prefix contributes.
// Inactive later groups still get whole-group derivatives, for the order search.
#include <vector>
#include <map>
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <utility>
#include <array>
#include <cassert>
using namespace std;
constexpr double lam=1.00000073, S=1.00000000942659;
struct Corner{double x,y,c; vector<pair<int,int>> dc;};
struct Ev{double m,da,db;int k;};
struct Grad{double a,b;int k;};
struct Point{double x,y;};
const double PI=acos(-1.);
double h[96][96];
struct Solver{
  int J,G;
  vector<Corner> corners;
  void init(int g,int n,int *ij,double *weights,int k){
    J=n; G=8*g; int phase=k%36; k/=36;
    map<pair<int,int>,Corner> mod;
    auto rect=[&](int x,int y,int w,int d,double v,int j){
      for(int i:{0,1})for(int l:{0,1}){
        auto &a=mod[{x+w*i,y+d*l}];
        a.x=x+w*i;a.y=y+d*l;
        int sign= (i==l?-1:1);a.c+=sign*v;
        if(j>=0)a.dc.push_back({j,sign}); else if(j < -1) a.dc.push_back({-2-j,-sign});
      }
    };
    for(int j=0;j<n;j++){
      auto p=ij+4*j;
      int x=p[0]*G+8*p[2],y=p[1]*G+8*p[3];
      // Zero the whole base in later squares. Keep the derivative!
      double v=j<=k?weights[j]:-lam*h[p[0]][p[1]];
      rect(x,y,8,8,v,j);
      if(x!=y)rect(y,x,8,8,v,j);
      if(phase%9 && j==k){
        double hole=-lam*h[p[0]][p[1]]-weights[j];
        int r=phase%9,t=phase/9;
        int xx=x+(t==1 ? 8-r : 0),yy=y+(t==3 ? 8-r : 0),w=t<2?r:8,d=t<2?8:r;
        rect(xx,yy,w,d,hole,-2-j); if(x!=y)rect(yy,xx,d,w,hole,-2-j);
      }
    }
    auto H=[](int i,int j){return (i<0||i>=96||j<0||j>=96)?0:h[i][j];};
    for(int i=0;i<=96;i++)for(int j=0;j<=96;j++){
      double v=lam*(H(i-1,j)+H(i,j-1)-H(i,j)-H(i-1,j-1));
      if(v==0)continue;
      auto a=mod.find({i*G,j*G});
      if(a==mod.end())corners.push_back({double(i*G),double(j*G),v,{}});
      else a->second.c+=v;
    }
    for(auto &r:mod)corners.push_back(r.second);
  }
  double chart(Point p, Point cent, int direction,double *deriv){
    // Coordinates in units of one patch square. For reflected charts corners change sign.
    bool flip=direction&2,swapxy=direction&1;
    vector<Ev> ev;
    vector<Grad> grad;
    double A=0,B=0;
    for(auto &u:corners){
      double c=flip?-u.c:u.c;
      Point ref=c<0?cent:p;
      double dx=u.x-ref.x,dy=ref.y-u.y,da=u.x-p.x,db=p.y-u.y;
      if(flip){dy=-dy;db=-db;}
      if(swapxy){swap(dx,dy);swap(da,db);dx=-dx;dy=-dy;da=-da;db=-db;}
      int k=-1;
      if(!u.dc.empty()){
        k=int(grad.size());
        grad.push_back({da*(flip?-1:1),db*(flip?-1:1),int(&u-corners.data())});
      }
      if(dy>0 || (dy==0 && dx>0)){
        A+=c*da;B+=c*db;
        if(k>=0)ev.push_back({0,0,0,k});
      }
      if(dy*(dy+dx)<0){
        int sgn=dx>0?1:-1;
        ev.push_back({-dy/dx,sgn*c*da,sgn*c*db,k<0?-1:(sgn>0?k:-k-2)});
      }
    }
    assert(abs(B)<1.e-5);
    B=0;
    sort(ev.begin(),ev.end(),[](auto &a,auto &b){return a.m<b.m;});
    double start=A;
    for(auto &e:ev){A+=e.da; B+=e.db;}
    double prev=1,risk=0,F=0,L=0;
    auto add=[&](double m){
      if(prev==m)return;
      double w=prev-m;
      if(m>0){
        double logterm=log(prev/m),inv=w/(m*prev);
        F+=A*w+B*logterm;
        L+=A*logterm+B*inv;
        risk+=A*A*w+2*A*B*logterm+B*B*inv;
      }else{F+=start*w;risk+=start*start*w;}
      prev=m;
    };
    for(auto it=ev.rbegin();it!=ev.rend();it++){
      auto &e=*it;
      add(e.m);
      if(e.k!=-1){
        auto &g=grad[e.k<0?-2-e.k:e.k];
        double value=(g.a*F+g.b*L)*(e.k<0?-2:2);
        for(auto [j,coeff]:corners[g.k].dc)deriv[j]+=value*coeff;
      }
      A-=e.da;B-=e.db;
    }
    add(0);
    return risk;
  }
  void calc(Point p,Point c,double *out){
    const double norm=S*S*3/(PI*PI*96*96*G*G);
    fill(out,out+J+1,0.);
    for(int k=0;k<4;k++)out[0]+=chart(p,c,k,out+1);
    for(int i=0;i<=J;i++)out[i]*=norm;
  }
};
extern "C" void run98(int g, int n,int *ij,double *weights,int m,double *queries,double *out,double *heights){
  for(int i=0;i<96;i++)for(int j=0;j<96;j++)h[i][j]=heights[96*i+j];
  int last=-1;
  Solver s;
  for(int t=0;t<m;t++){
    double *q=queries+5*t;
    int k=int(q[0]);
    if(k!=last){s.corners.clear();s.init(g,n,ij,weights,k);last=k;}
    s.calc({8*q[1],8*q[2]},{8*q[3],8*q[4]},out+t*(n+1));
  }
}
