// Independent two-node simulator: mode d = domino (x: pre pMOS, a nMOS; out: inverter from x), mode l = cross-coupled latch.
#include "bsim.hpp"
#include <random>
#include <array>
using namespace std;struct Ph{double T,o0,o1,a[4],pin[4],j;vector<array<double,4>> L;};
Mos N,P;mt19937_64 g(7);double U(double a,double b){return a+(b-a)*uniform_real_distribution<double>(0,1)(g);}
int main(int c,char**v){auto K=readCard(v[1]);N=Mos(K[0],1,1);P=Mos(K[1],-1,1);bool dom=v[2][0]=='d';ifstream in(v[3]);int n=atoi(v[4]);double f=atof(v[5]);if(c>6)g.seed(atoi(v[6]));
 double C[2],I[4];int nc;in>>C[0]>>C[1];for(double&x:I)in>>x;in>>nc;vector<vector<Ph>> S(nc);
 for(auto&s:S){int k;in>>k;s.resize(k);for(auto&p:s){in>>p.T>>p.o0>>p.o1;for(double&x:p.a)in>>x;for(double&x:p.pin)in>>x;int m;in>>p.j>>m;p.L.resize(m);for(auto&r:p.L)for(double&x:r){in>>x;x/=1e9;}}}
 if(!in){puts("read");return 2;}
 double ms=1e9;long bad=0,traces=0;double e[4]={9,-9,9,-9};double need=1e9;
 for(int tr=0;tr<n;tr++){++traces;bool cor=tr&1;double of[4];for(double&x:of)x=cor?(g()%2?.03:-.03):U(-.03,.03);
  double V[2]={cor?I[g()%2]/1e3:U(I[0],I[1])/1e3,cor?I[2+g()%2]/1e3:U(I[2],I[3])/1e3},pin[2]={0,0};
  auto F=[&](const double*V,double*Q,double*J){Out a,b,c,d;
    if(dom){a=P.eval(V[0],pin[0]+of[0],1,1);b=N.eval(V[0],pin[1]+of[1],0,0);c=P.eval(V[1],V[0]+of[2],1,1);d=N.eval(V[1],V[0]+of[3],0,0);
      Q[0]=a.q[0]+b.q[0]+c.q[1]+d.q[1];J[0]=-(a.i[0]+b.i[0]+c.i[1]+d.i[1]);Q[1]=c.q[0]+d.q[0];J[1]=-(c.i[0]+d.i[0]);}
    else{a=P.eval(V[0],V[1]+of[0],1,1);b=N.eval(V[0],V[1]+of[1],0,0);c=P.eval(V[1],V[0]+of[2],1,1);d=N.eval(V[1],V[0]+of[3],0,0);
      Q[0]=a.q[0]+b.q[0]+c.q[1]+d.q[1];J[0]=-(a.i[0]+b.i[0]+c.i[1]+d.i[1]);Q[1]=c.q[0]+d.q[0]+a.q[1]+b.q[1];J[1]=-(c.i[0]+d.i[0]+a.i[1]+b.i[1]);}
    for(int k:{0,1})Q[k]+=C[k]*(V[k]-.5);};
  double D[2][2];bool have=false;
  auto inv=[&](const double*z,double*V,double*J){double last=1e9;for(int it=0;it<80;it++){double Q[2],q[2],r[2],j[2];F(V,Q,J);r[0]=z[0]-Q[0];r[1]=z[1]-Q[1];
     double e=fabs(r[0])+fabs(r[1]);if(e<1e-8)return;if(!have||e>.2*last){for(int k:{0,1}){double w[2]={V[0],V[1]};w[k]+=1e-5;F(w,q,j);for(int m:{0,1})D[m][k]=(q[m]-Q[m])*1e5;}have=true;}
     last=e;double de=D[0][0]*D[1][1]-D[0][1]*D[1][0],a=(D[1][1]*r[0]-D[0][1]*r[1])/de,b=(D[0][0]*r[1]-D[1][0]*r[0])/de;
     V[0]+=max(-.15,min(.15,a));V[1]+=max(-.15,min(.15,b));}puts("newton");exit(3);};
  double z[2],J[2],A[2]={0,0};F(V,z,J);double u[2]={0,0},next=U(0,10);int style=tr/2%3;double B=.05*f;int sg[2]={g()%2?1:-1,g()%2?1:-1};
  if(style==0)for(int k:{0,1})u[k]=sg[k]*B/10;double clock=0;bool broke=false;
  for(int cy=0;cy<(dom?2:8);cy++){auto&s=S[g()%nc];for(auto&p:s){for(int k:{0,1})pin[k]=(cor?p.pin[2*k+g()%2]:U(p.pin[2*k],p.pin[2*k+1]))/1e3;
    z[0]+=(cor?(g()%2?1:-1):U(-1,1))*p.j;inv(z,V,J);
    auto chk=[&](double t){int i=min(int(t),(int)p.L.size()-2);double w=t-i;for(int k=0;k<4;k++){double lev=p.L[i][k]*(1-w)+p.L[i+1][k]*w;double m=lev+A[k/2]-(k%2?-1:1)*z[k/2];ms=min(ms,m);if(m<0)broke=true;}
      if(t>=p.o0&&t<=p.o1){for(int k:{0,1}){if(1e3*V[k]<=p.a[2*k]||1e3*V[k]>=p.a[2*k+1])broke=true;
        need=min(need,min(1e3*V[k]-p.a[2*k],p.a[2*k+1]-1e3*V[k]));}}
      e[0]=min(e[0],V[0]);e[1]=max(e[1],V[0]);e[2]=min(e[2],V[1]);e[3]=max(e[3],V[1]);};
    chk(0);int m=int(p.T*2);double h=p.T/m;for(int i=0;i<m;i++){
      if(style&&clock>=next){for(int k:{0,1}){double q=(style==1?sg[k]:(g()%2?1:-1))*B;z[k]+=q;A[k]+=fabs(q);}next=clock+10.25;inv(z,V,J);chk(i*h);}
      double k1[2],k2[2],k3[2],k4[2],w[2],v2[2]={V[0],V[1]};
      inv(z,v2,k1);for(int k:{0,1})k1[k]+=u[k],w[k]=z[k]+h/2*k1[k];inv(w,v2,k2);for(int k:{0,1})k2[k]+=u[k],w[k]=z[k]+h/2*k2[k];
      inv(w,v2,k3);for(int k:{0,1})k3[k]+=u[k],w[k]=z[k]+h*k3[k];inv(w,v2,k4);for(int k:{0,1}){k4[k]+=u[k];z[k]+=h/6*(k1[k]+2*k2[k]+2*k3[k]+k4[k]);A[k]=max(0.,A[k]+h*(fabs(u[k])-.005));}
      inv(z,V,J);clock+=h;chk((i+1)*h);}}}
  bad+=broke;}
 printf("%s x%.0f: %ld traces, broken %ld, least barrier slack %.5f fC, least voltage margin to claim %.1f mV, ranges %.0f..%.0f / %.0f..%.0f mV\n",v[2],f,traces,bad,ms,need,1e3*e[0],1e3*e[1],1e3*e[2],1e3*e[3]);}
