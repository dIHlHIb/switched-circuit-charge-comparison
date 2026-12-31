// Independent simulator of the dynamic NOR. Physics: bsim.hpp. State: total drain charge.
// The only thing read from the certified side is its certificate (levels), as the claim to be broken.
#include "bsim.hpp"
#include <random>
#include <array>
using namespace std;
typedef vector<array<double,2>> Lev;
struct Cert{vector<array<double,2>> load;vector<array<array<Lev,2>,4>> k;};
Cert readCert(const char*f){Cert c;ifstream in(f);int n;in>>n;c.load.resize(n);c.k.resize(n);
  for(int i=0;i<n;i++){in>>c.load[i][0]>>c.load[i][1];for(int l=0;l<4;l++)for(int p=0;p<2;p++){int m;in>>m;c.k[i][l][p].resize(m);for(auto&a:c.k[i][l][p]){in>>a[0]>>a[1];a[0]/=1e9;a[1]/=1e9;}}}
  if(!in){cerr<<"cert";exit(2);}return c;}
struct Phase{int cs;double pin[3];double jump;double dur;};
struct Pulse{double t,q;}; // signed charge, applied as the limit of a narrow pulse
struct Trace{double C,off[3],V0;double pin0[3];vector<Phase> ph;vector<Pulse> pu;double rate=0;/*signed constant current*/};
struct Res{double hiLow=-9,loHigh=9,maxLow11=-9,minLow=9,maxHigh=-9,margin=1e9,ret=1e9;long steps=0;double vmin=9,vmax=-9;double when=0;int wcase=-1;};
Mos N,Pm;double DT=.1;const double obs[2][2]={{16,50},{30,50}};int sched=0;
// Device curves for a fixed gate voltage on a 1 mV grid, 4-point cubic between nodes. DIRECT=1 bypasses it.
int DIRECT=0;const double V0T=-.3;const int NT=1601;
struct Tab{vector<double> q,i;};
map<pair<int,long>,Tab> store;
const Tab& tab(int pol,double g){auto k=make_pair(pol,lround(g*1e9));auto it=store.find(k);if(it!=store.end())return it->second;
  if(store.size()>3000)store.clear();Tab t;t.q.resize(NT);t.i.resize(NT);const Mos&m=pol?Pm:N;
  for(int j=0;j<NT;j++){Out o=m.eval(V0T+j*1e-3,g,pol,pol);t.q[j]=o.q[0];t.i[j]=-o.i[0];}return store[k]=t;}
struct Sys{double C;Tab s;const Trace*T;const double*pin;
  void setup(const Trace&t,const double*p){T=&t;pin=p;C=t.C;if(DIRECT)return;Tab a=tab(1,p[0]+t.off[0]),b=tab(0,p[1]+t.off[1]),c=tab(0,p[2]+t.off[2]);
    s.q.resize(NT);s.i.resize(NT);for(int j=0;j<NT;j++){s.q[j]=a.q[j]+b.q[j]+c.q[j]+C*(V0T+j*1e-3-.5);s.i[j]=a.i[j]+b.i[j]+c.i[j];}}
  void f(double V,double&Q,double&I)const{
    if(DIRECT){Out a=Pm.eval(V,pin[0]+T->off[0],1,1),b=N.eval(V,pin[1]+T->off[1],0,0),c=N.eval(V,pin[2]+T->off[2],0,0);
      Q=C*(V-.5)+a.q[0]+b.q[0]+c.q[0];I=-(a.i[0]+b.i[0]+c.i[0]);return;}
    double x=(V-V0T)*1e3;int j=int(x);if(j<1||j>NT-3){cerr<<"range "<<V<<"\n";exit(3);}double w=x-j;
    double c0=-w*(w-1)*(w-2)/6,c1=(w+1)*(w-1)*(w-2)/2,c2=-(w+1)*w*(w-2)/2,c3=(w+1)*w*(w-1)/6;
    Q=c0*s.q[j-1]+c1*s.q[j]+c2*s.q[j+1]+c3*s.q[j+2];I=c0*s.i[j-1]+c1*s.i[j]+c2*s.i[j+1]+c3*s.i[j+2];}
  double inv(double z,double V)const{double Q,I,Q2,I2;for(int i=0;i<60;i++){f(V,Q,I);double r=z-Q;if(fabs(r)<1e-10)return V;
      f(V+1e-5,Q2,I2);double d=r*1e-5/(Q2-Q);d=max(-.1,min(.1,d));V=max(-.29,min(1.29,V+d));}cerr<<"newton\n";exit(3);}
  double cur(double z,double&V)const{V=inv(z,V);double Q,I;f(V,Q,I);return I;}
};
Res run(const Trace&T,const Cert&K,bool scaleA=true){Res R;
  int cell=min(int(T.C-12),3);if(T.C<12)cell=0;const double r=.005;
  Sys s;s.setup(T,T.pin0);double Q,I;s.f(T.V0,Q,I);double z=Q,V=T.V0,A=0,t0=0;size_t ip=0;
  for(size_t k=0;k<T.ph.size();k++){const Phase&p=T.ph[k];z+=p.jump;s.setup(T,p.pin);V=s.inv(z,V);
    int kind=k%2;const Lev&L=K.k[cell][p.cs][kind];
    auto check=[&](double t){double x=min(max(t,0.),p.dur);int i=min(int(x),(int)L.size()-2);double w=x-i;
      double kp=L[i][0]*(1-w)+L[i+1][0]*w,km=L[i][1]*(1-w)+L[i+1][1]*w;
      double m=min(kp+A-z,km+A+z);if(m<R.margin){R.margin=m;R.when=t0+t;R.wcase=p.cs*10+kind;}
      R.vmin=min(R.vmin,V);R.vmax=max(R.vmax,V);
      if(kind==0&&t>=obs[sched][0]-1e-9&&t<=obs[sched][1]+1e-9){if(p.cs==0){R.loHigh=min(R.loHigh,V);R.maxHigh=max(R.maxHigh,V);}
        else{R.minLow=min(R.minLow,V);if(p.cs==3)R.maxLow11=max(R.maxLow11,V);else R.hiLow=max(R.hiLow,V);}}};
    double t=0;check(0);
    while(t<p.dur-1e-12){
      while(ip<T.pu.size()&&T.pu[ip].t<=t0+t+1e-12){double q=T.pu[ip++].q;z+=q;A+=fabs(q);V=s.inv(z,V);check(t);}
      double nx=min(p.dur,floor(t+1e-9)+1); if(ip<T.pu.size())nx=min(nx,T.pu[ip].t-t0);
      int n=max(1,(int)ceil((nx-t)/DT-1e-9));double h=(nx-t)/n;
      for(int i=0;i<n;i++){double v=V;double a=s.cur(z,v)+T.rate;double b=s.cur(z+h/2*a,v)+T.rate,c=s.cur(z+h/2*b,v)+T.rate,d=s.cur(z+h*c,v)+T.rate;
        z+=h/6*(a+2*b+2*c+d);V=s.inv(z,V);A=max(0.,A+h*(fabs(T.rate)-r));R.steps++;check(t+(i+1)*h);}
      t=nx;}
    // pulse exactly at the end belongs to this phase
    while(ip<T.pu.size()&&T.pu[ip].t<=t0+p.dur+1e-12){double q=T.pu[ip++].q;z+=q;A+=fabs(q);V=s.inv(z,V);check(p.dur);}
    if(kind==1){auto e=K.k[cell][0][0][0];e[0]-=.03;e[1]-=.03;R.ret=min(R.ret,min(e[0]+A-z,e[1]+A+z));}
    t0+=p.dur;}
  return R;}
bool legal(const Trace&T,double B){ // sliding closed 10 ps window, all pulses + constant part
  for(size_t i=0;i<T.pu.size();i++){double s=0;for(size_t j=i;j<T.pu.size()&&T.pu[j].t<=T.pu[i].t+10;j++)s+=fabs(T.pu[j].q);if(s+10*fabs(T.rate)>B+1e-12)return false;}
  if(10*fabs(T.rate)>B+1e-12)return false;
  if(T.C<12||T.C>16||T.V0<.96||T.V0>1.04)return false;for(double o:T.off)if(fabs(o)>.03+1e-12)return false;
  for(auto&p:T.ph)if(fabs(p.jump)>.03+1e-12)return false;return true;}
mt19937_64 rng(20261230);double U(double a,double b){return a+(b-a)*uniform_real_distribution<double>(0,1)(rng);}int Z(int n){return rng()%n;}
void setPins(double*p,int cs,bool ev,bool corner){auto lv=[&](bool h){double x=corner?(Z(2)?.01:0.):U(0,.01);return h?.99+x:x;};
  p[0]=lv(ev);p[1]=lv(ev&&(cs&2));p[2]=lv(ev&&(cs&1));}
Trace randomTrace(int cyc,double B,double pre,int style){Trace T;bool corner=style&1;T.C=corner?(Z(2)?12:16):U(12,16);
  for(double&o:T.off)o=corner?(Z(2)?.03:-.03):U(-.03,.03);T.V0=corner?(Z(2)?.96:1.04):U(.96,1.04);setPins(T.pin0,0,false,corner);
  for(int i=0;i<cyc;i++){int cs=Z(4);Phase e{cs,{},corner?(Z(2)?.03:-.03):U(-.03,.03),50},r{cs,{},corner?(Z(2)?.03:-.03):U(-.03,.03),pre};
    setPins(e.pin,cs,true,corner);setPins(r.pin,cs,false,corner);T.ph.push_back(e);T.ph.push_back(r);}
  double tot=cyc*(50+pre);int kind=style/2%4;
  if(kind==0){T.rate=(Z(2)?1:-1)*B/10;}
  else if(kind==1){int s=Z(2)?1:-1;for(double t=U(0,10);t<tot;t+=10.000001)T.pu.push_back({t,s*B});}
  else if(kind==2){for(double t=U(0,10);t<tot;t+=10.000001+U(0,3))T.pu.push_back({t,(Z(2)?1:-1)*B});}
  else {// random split with legality by period: same random split repeated with period 10+
    int m=2+Z(5);vector<double> a(m),w(m);double s=0;for(double&x:a)x=U(0,10);sort(a.begin(),a.end());for(double&x:w)s+=x=U(0,1);
    for(double b=0;b<tot;b+=10.000001)for(int i=0;i<m;i++)if(b+a[i]<tot)T.pu.push_back({b+a[i],(Z(2)?1:-1)*B*w[i]/s});}
  return T;}
int main(int c,char**v){auto P=readCard(v[1]);Cert K=readCert(v[2]);sched=atoi(v[3]);int n=atoi(v[4]);int cv=atoi(v[5]),gf=atoi(v[6]);double B=.05*atof(v[7]);if(c>8)DT=atof(v[8]);
  if(c>9)rng.seed(atoi(v[9]));
  if(c>10)DIRECT=atoi(v[10]);
  N=Mos(P[0],1,cv);Pm=Mos(P[1],-1,cv);N.gateform=Pm.gateform=gf;double pre=sched?100:39;
  Res W;long bad=0,ill=0,steps=0;auto merge=[&](const Res&r){W.hiLow=max(W.hiLow,r.hiLow);W.maxLow11=max(W.maxLow11,r.maxLow11);W.loHigh=min(W.loHigh,r.loHigh);W.maxHigh=max(W.maxHigh,r.maxHigh);W.minLow=min(W.minLow,r.minLow);
     if(r.margin<W.margin){W.margin=r.margin;W.when=r.when;W.wcase=r.wcase;}W.ret=min(W.ret,r.ret);W.vmin=min(W.vmin,r.vmin);W.vmax=max(W.vmax,r.vmax);steps+=r.steps;
     const double e[2][3]={{.265,.060,.935},{.055,.045,.935}};
     if(r.margin<0||r.ret<0||r.hiLow>e[sched][0]||r.maxLow11>e[sched][1]||r.loHigh<e[sched][2]||r.maxHigh>1.15||r.minLow<-.05)bad++;};
  auto show=[&](const char*s,long m){printf("%s: %ld traces, %ld steps, illegal %ld, broken %ld\n  worst low 01/10 %.2f mV, low 11 %.2f mV, worst high %.2f mV, lowest low %.2f, highest high %.2f, V range %.1f..%.1f mV\n  smallest barrier slack %.6f fC (case/phase %d at %.2f ps), smallest cycle-return slack %.6f fC\n",
     s,m,steps,ill,bad,1e3*W.hiLow,1e3*W.maxLow11,1e3*W.loHigh,1e3*W.minLow,1e3*W.maxHigh,1e3*W.vmin,1e3*W.vmax,W.margin,W.wcase,W.when,W.ret);fflush(stdout);};
  for(int i=0;i<n;i++){Trace T=randomTrace(3,B,pre,i%8);if(!legal(T,.05))ill++;merge(run(T,K));}
  show("random/corner, 3 cycles",n);
  if(getenv("NOADV"))return 0;
  // adversary: coordinate search over all corners and pulse phase for 7 goals
  W=Res();bad=ill=steps=0;long m=0;
  for(int goal=0;goal<7;goal++)for(int rs=0;rs<(n>=500?6:1);rs++){
    auto score=[&](const Trace&T){Res r=run(T,K);m++;if(!legal(T,.05))ill++;merge(r);
      return goal==0?r.hiLow:goal==1?r.maxLow11:goal==2?-r.loHigh:goal==3?-r.margin*10:goal==4?-r.ret*10:goal==5?-r.minLow:r.maxHigh;};
    // parameters: C off3 V0 pins jumps pulse phase, sign per 10 ps slot
    Trace T=randomTrace(2,B,pre,1+2*1);T.C=Z(2)?12:16;
    vector<int> sg(40);for(int&x:sg)x=Z(2)?1:-1;double ph=U(0,10);double tot=2*(50+pre);
    if(goal==0||goal==1||goal==2){int cs=goal==0?1+Z(2):goal==1?3:0;T.ph[2].cs=cs;setPins(T.ph[2].pin,cs,true,true);T.ph[3].cs=cs;}
    auto build=[&](Trace&X){X.pu.clear();int i=0;for(double t=ph;t<tot;t+=10.000001)X.pu.push_back({t,sg[i++]*B});};
    build(T);double best=score(T);
    for(int pass=0;pass<3;pass++){double was=best;
      auto attempt=[&](auto&&mut,auto&&undo){Trace S=T;mut(S);build(S);double x=score(S);if(x>best+1e-12){best=x;T=S;}else undo();};
      auto none=[]{};
      for(double cc:{12.,12.999999,13.,14.,15.,16.})attempt([&](Trace&S){S.C=cc;},none);
      for(int j=0;j<3;j++)attempt([&](Trace&S){S.off[j]*=-1;},none);
      attempt([&](Trace&S){S.V0=S.V0>1?.96:1.04;},none);
      for(size_t k=0;k<T.ph.size();k++){attempt([&](Trace&S){S.ph[k].jump*=-1;},none);
        for(int j=0;j<3;j++)attempt([&](Trace&S){double&x=S.ph[k].pin[j];double b=x>.5?.99:0;x=x-b>.005?b:b+.01;},none);}
      for(int j=0;j<int(tot/10)+1;j++){sg[j]*=-1;Trace S=T;build(S);double x=score(S);if(x>best+1e-12){best=x;T=S;}else sg[j]*=-1;}
      double keep=ph;for(double q:{0.,1.,2.,3.,4.,5.,6.,7.,8.,9.,9.999,keep-.3,keep+.3}){if(q<0||q>=10)continue;double o=ph;ph=q;Trace S=T;build(S);double x=score(S);if(x>best+1e-12){best=x;T=S;}else ph=o;}
      if(best<=was+1e-9)break;}
  }
  show("adversarial search, 2 cycles",m);
}
