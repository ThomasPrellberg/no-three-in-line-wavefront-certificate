#define main upstream_main
#include "../baseline/release.cpp"
#undef main
#include <random>
#include <ctime>
int main() {
 ifstream a("h.in"),b("t.in"); for(auto&r:h)for(I&v:r)a>>v;for(auto&r:phi)for(I&v:r)b>>v;
 setup(); std::mt19937 rng(9471171);
 for(int batch=0;batch<64;batch++){
  long double calls[2]={},cpu[2]={}; int maxlevel=0,nhot=0; auto start=chrono::steady_clock::now();
  for(int i=0;i<40;i++)for(int j=i;j<40;j++)if(h[i][j]){
   I X=i*A+(rng()%A),Y=j*A+(rng()%A);bool old=true;
   for(int l=0;l<16;l++){I d=A>>l;N=clamp(int(2097152/d),128,65536);
    int dep=d>=2048?1:d>=256?2:d>=64?3:d>=16?4:5;
    auto t0=std::clock();W r=check(X/d*d,Y/d*d,d,dep);
    long double t=static_cast<long double>(std::clock()-t0)/CLOCKS_PER_SEC;
    for(int k=0;k<2;k++)if(k||old){ long double w=I(1)<<(2*l);calls[k]+=w;cpu[k]+=w*t;}
    if(r<=denom()/100000*328986)old=false;
    if(l>=12)nhot++;maxlevel=max(maxlevel,l);
    if(r<=denom()/1000000*3273470||d==2)break;
   }
  }
  cout<<batch<<" old "<<double(calls[0])<<" "<<double(cpu[0]/3600)<<" new "<<double(calls[1])<<" "<<double(cpu[1]/3600)<<" maxlev "<<maxlevel<<" hot "<<nhot<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-start).count()<<endl;
 }
}
