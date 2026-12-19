#include <cmath>
#include <algorithm>
#include <vector>
using namespace std;
const int L=96;
inline double clk(const double*t,double x,double y){
 return (1-max(x,y))*t[0]+min(x,y)*t[L+2]+(x>y?(x-y)*t[L+1]:(y-x)*t[1]);
}
inline double frac(double a,double b,double t){
 if (t>=max(a,b))return 1;
 if (t<=min(a,b))return 0;
 return (t-min(a,b))/abs(a-b);
}
extern "C" void gram(const double* T, const double* X,const double* Y,const int* idx,int hs,int N,double px,double py,double *M) {
 int ip=min(L-1,int(px)),jp=min(L-1,int(py));
 double tp=clk(T+ip*(L+1)+jp,px-ip,py-jp);
 double b=17./18,d=289./4608;
 vector<double> w(hs);
 vector<int> act(hs);
 for(int flip=0;flip<2;++flip) {
 double x=flip?py:px,y=flip?px:py;
 for(int k=-N;k<N;k++){
 int sz=0;
 double m=(k+.5)/N;
 double a=0,c=0;
 for(int i=0;i<L;i++){
 double yy=y+m*(i-x);
 int j0=floor(yy), j1=floor(yy+m);
 for(int j=max(0,min(j0,j1));j<=min(L-1,max(j0,j1));j++){
 double h=yy-j;
 double l=0,r=1;
 if(j0!=j1){double split=(max(j0,j1)-yy)/m;if(j==j0)r=split;else l=split;}
 if(r<=l)continue;
 int p=i*L+j,id=idx[p];
 a+=X[p]*(r-l);
 auto t=T+i*(L+1)+j;
 if(tp<=min({t[0],t[1],t[L+1],t[L+2]}))continue;
 double len=r-l;
 if(tp<max({t[0],t[1],t[L+1],t[L+2]})){
 double diag=h/(1-m);
 auto cut=[&](double l,double r){
 double t0=clk(t,l,h+m*l),t1=clk(t,r,h+m*r);
 return (r-l)*frac(t0,t1,tp);
 };
 len=(diag>l&&diag<r)?cut(l,diag)+cut(diag,r):cut(l,r);
 }
 c+=Y[p]*len;
 if(id>0 && len>0){
 if(w[id]==0)act[sz++]=id;
 w[id]+=len;
 }
 }}
 M[0]+=b*(a+c)*(a+c)+d*c*c;
 for(int u=0;u<sz;++u){
 int i=act[u];M[i]+=w[i]*(b*(a+c)+d*c);
 for(int v=0;v<sz;v++){int j=act[v];M[i*hs+j]+=(b+d)*w[i]*w[j];}
 }
 for(int u=0;u<sz;++u)w[act[u]]=0;
 }}
 for(int i=1;i<hs;i++)M[hs*i]=M[i];
 double fac=3/(M_PI*M_PI*N*L*L);
 for(int j=0;j<hs*hs;j++)M[j]*=fac;
}
