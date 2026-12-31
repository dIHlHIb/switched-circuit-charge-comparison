// Independent floating-point evaluator of the BSIM4 equations, read from the raw model card. It shares no
// code with law.hpp. 27 C, W=1 um, L=45 nm. Charges in fC, currents in mA into the terminals.
// cvcharge 1 and gateform 0 are the choices made by the certified law. The others are for sensitivity.
#pragma once
#include <cmath>
#include <map>
#include <string>
#include <fstream>
#include <sstream>
#include <iostream>
#include <vector>
#include <algorithm>
#include <cstdlib>
using std::string; using std::vector;
typedef std::map<string,double> Par;
inline std::vector<Par> readCard(const char* f){
  std::vector<Par> m(2); std::ifstream in(f); string l; int cur=-1;
  if(!in){std::cerr<<"no card\n";exit(2);}
  while(std::getline(in,l)){
    if(l.empty()||l[0]=='*')continue;
    for(char&c:l){c=tolower(c); if(c=='='||c=='+'){ if(c=='+'&&&c!=&l[0]) continue; if(c=='=')c=' '; else c=' ';}}
    std::istringstream s(l); string a; s>>a;
    if(a==".model"){string n,t;s>>n>>t;cur=t=="nmos"?0:t=="pmos"?1:-1;string x;while(s>>x){string v;if(s>>v)m[cur][x]=atof(v.c_str());}continue;}
    if(cur<0)continue;
    do{string v;if(!(s>>v))break;m[cur][a]=atof(v.c_str());}while(s>>a);
  }
  return m;
}
const double MAXE=5.834617425e14,MINE=1.713908431e-15,TH=34;
inline double cexp(double x){return x>TH?MAXE*(1+x-TH):x<-TH?MINE:std::exp(x);}
inline double cexp0(double x){return x>TH?MAXE:x<-TH?MINE:std::exp(x);}
struct Out{double q[4],i[4];}; // D G S B
struct Mos{
  Par p; int type; int cvcharge; // cvcharge 0 = BSIM4 default, 1 = alternative subthreshold C-V
  double W,L,Vt,phi,sphi,vbi,Xd0,coxe,coxp,cdep0,fac,litl,vth0,vfbzb,ni,mst,th0,throut,vtfb2,cf,ldeb,acde,abcv,WJ;
  double g(const char* k,double d=0)const{auto i=p.find(k);return i==p.end()?d:i->second;}
  double theta(double x)const{ if(x>=TH)return 1/(MAXE-2); double e=std::exp(x),t=e-1;return e/(t*t+2*e*MINE);}
  int gateform=0; // 0: documented charge-balanced form (Vc/2), 1: Abulk*Vc form
  static constexpr double es=1.03594e-10,q0=1.60219e-19;
  Mos(){}
  Mos(const Par& a,int ty,int cv):p(a),type(ty),cvcharge(cv){
    double T=300.15; Vt=8.617087e-5*T;
    W=1e-6-2*g("wint");L=45e-9+g("xl")-2*g("lint");WJ=1e-6-2*g("dwj");
    double eox=g("epsrox")*8.85418e-12;coxe=eox/g("toxe");coxp=eox/g("toxp");
    double Eg=1.16-7.02e-4*T*T/(T+1108);ni=1.45e10*std::exp(21.5565981-Eg/(2*Vt));
    double N=g("ndep");phi=Vt*std::log(N/ni)+g("phin")+0.4;sphi=std::sqrt(phi);
    vbi=Vt*std::log(g("nsd")*N/ni/ni);Xd0=std::sqrt(2*es*phi/(q0*N*1e6));cdep0=std::sqrt(q0*es*N*1e6/2/phi);
    fac=std::sqrt(es/coxe);litl=std::sqrt(3*g("xj")*g("toxe"));vth0=type*g("vth0");
    mst=0.5+std::atan(g("minv"))/M_PI;
    double lt0=fac*std::sqrt(Xd0);
    th0=theta(g("dsub")*L/lt0);throut=g("pdiblc1")*theta(g("drout")*L/lt0)+g("pdiblc2");
    vfbzb=vth0-g("dvt0")*theta(g("dvt1")*L/lt0)*(vbi-phi)-phi-g("k1")*sphi;
    double t3=vth0-g("vfb")-phi;vtfb2=std::max(0.,4*t3);
    cf=2*eox/M_PI*std::log(1+4e-7/g("toxe"));
    ldeb=std::sqrt(es*Vt/(q0*N*1e6))/3;acde=g("acde")*std::pow(N/2e16,-0.25);
    abcv=1+std::pow(1e-7/L,0.6);
  }
  double poly(double v)const{
    double t0=g("vfb")+phi,ng=g("ngate");
    if(!(ng>1e18&&ng<1e25&&v>t0))return v;
    double T1=1e6*q0*es*ng/coxe/coxe,T8=v-t0,T4=std::sqrt(1+2*T8/T1),T2=2*T8/(T4+1),T3=.5*T2*T2/T1,T7=1.12-T3-.05;
    return v-(1.12-.5*(T7+std::sqrt(T7*T7+.224)));
  }
  static double smin(double sat,double v,double d){ // Vdseff
    double a=sat-v-d,b=std::sqrt(a*a+4*d*sat);double r=a>=0?sat-.5*(a+b):sat*(1-2*d/(b-a));
    if(v==0)r=0; return std::min(r,v);
  }
  // Intrinsic+gate currents for Vds>=0, then exchange outside
  Out nform(double vd,double vg,double vs,double vb)const{
    bool rev=vd<vs; double D=rev?vs:vd,S=rev?vd:vs;
    double Vds=D-S,Vgs=vg-S,Vbs=vb-S,Vgd=vg-D,Vbd=vb-D;
    double k1=g("k1"),k2=g("k2");
    double vbsc=-30;
    double t0=Vbs-vbsc-1e-3,Vb=vbsc+.5*(t0+std::sqrt(t0*t0-4e-3*vbsc));
    {double t9=.95*phi,a=t9-Vb-1e-3;Vb=t9-.5*(a+std::sqrt(a*a+4e-3*t9));}
    double Ph=phi-Vb,sP=std::sqrt(Ph),Xd=Xd0*sP/sphi;
    double lt1=fac*std::sqrt(Xd)*(1+g("dvt2")*Vb);
    double Th0=theta(g("dvt1")*L/lt1);
    double n=1+(g("nfactor")*es/Xd+g("cit"))/coxe;
    double Vth=vth0+k1*sP-k1*sphi-k2*Vb-g("dvt0")*Th0*(vbi-phi)-(g("eta0")+g("etab")*Vb)*th0*Vds;
    Vth-=n*Vt*std::log(L/(L+g("dvtp0")*(1+std::exp(-g("dvtp1")*Vds))));
    double Vge=poly(Vgs),Vgde=poly(Vgd),Vgst=Vge-Vth;
    auto vgst=[&](double m,double voff){
      double T0=n*Vt,a=m*Vgst/T0;double T10=a>TH?m*Vgst:a<-TH?T0*std::log(1+MINE):T0*std::log(1+std::exp(a));
      double b=(voff-(1-m)*Vgst)/T0;double e=b<-TH?MINE:b>TH?MAXE:std::exp(b);
      return T10/(m+n*coxe/cdep0*e);};
    double Vgt=vgst(mst,g("voff"));
    double tmp=2*std::sqrt(g("xj")*Xd),T5=L/(L+tmp),T1=.5*k1/sP+k2,A0=1+T1*g("a0")*T5;
    double Ab=A0-T1*g("ags")*g("a0")*T5*T5*T5*Vgt,kt=1/(1+g("keta")*Vb);Ab*=kt;A0*=kt;
    double T3=(Vgt+2*Vth)/g("toxe"),ue=g("u0")/(1+T3*(g("ua")+g("uc")*Vb+g("ub")*T3));
    double Rds=.5*g("rdsw")/(WJ*1e6)*(1+std::sqrt(1.01));
    double WV=W*g("vsat")*coxe*Rds,EL=2*g("vsat")/ue*L,V2=Vgt+2*Vt;
    double a=2*Ab*Ab*WV,b=V2+Ab*EL+3*Ab*V2*WV,c=V2*(EL+2*V2*WV);
    double Vsat=2*c/(b+std::sqrt(b*b-2*a*c));
    double Vde=smin(Vsat,Vds,g("delta")),dif=Vds-Vde;
    double Vas=(EL+Vsat+2*WV*Vgt*(1-.5*Ab*Vsat/V2))/(1+WV*Ab);
    auto cen=[&](double v){double tc=1.9e-9/(1+std::pow((v+(vtfb2>0?vtfb2:1e-20))/(2e8*g("toxp")),.7));return es*coxp/(es+coxp*tc);};
    double beta=ue*cen(Vgt)*W/L,gche=beta*Vgt*(1-.5*Vde*Ab/V2)/(1+Vde/EL),Idl=gche/(1+gche*Rds);
    double FP=1/(1+g("fprout")*std::sqrt(L)/V2),PV=1+g("pvag")/EL*Vgt;
    double Cc=MAXE,VAC=MAXE;
    if(dif>1e-10){Cc=FP*PV*(1+Rds*Idl)*(L+Vsat/(EL/L))/(g("pclm")*litl);VAC=Cc*dif;}
    double VAD=(V2-V2*Ab*Vsat/(V2+Ab*Vsat))/throut/(1+g("pdiblcb")*Vb)*PV;
    double VAT=(1+(1+g("pditsl")*L)*std::exp(g("pditsd")*Vds))/g("pdits")*FP;
    double Id=Idl*(1+dif/VAD)*(1+dif/VAT)*(1+std::log((Vas+VAC)/Vas)/Cc);
    double T2=(g("alpha0")+g("alpha1")*L)/L;
    double Isub=T2*dif*(dif>g("beta0")/TH?std::exp(-g("beta0")/dif):MINE)*Id*Vde;
    double ps=g("pscbe1")*litl;
    double VSC=L/g("pscbe2")*(dif>ps/TH?std::exp(ps/dif):MAXE);
    Id=Id*(1+dif/VSC)*Vde;
    // gidl / gisl (physical junction sides under exchange have equal parameters)
    auto gidl=[&](double vds,double vge,double vbx){
      double t=(vds-vge-g("egidl"))/(3*g("toxe"));if(t<=0||vbx>0)return 0.;
      double r=g("bgidl")/t,I=g("agidl")*WJ*t*(r<100?std::exp(-r):3.720075976e-44);
      double z=-vbx*vbx*vbx;return I*z/(g("cgidl")+z);};
    double Igidl=gidl(Vds,Vge,Vbd),Igisl=gidl(-Vds,Vgde,Vbs);
    // oxide potentials
    double v3=vfbzb-Vge+Vb-.02,Vfe=vfbzb-.5*(v3+std::sqrt(v3*v3+.08*std::fabs(vfbzb)));
    double Voa=std::max(0.,vfbzb-Vfe);
    double t3=Vge-Vfe-Vb-Vgt,hk=.5*k1,Vox=(t3<0?-t3:k1*(std::sqrt(hk*hk+t3)-hk))+Vgt;
    double tr=std::pow(g("toxref")/g("toxe"),g("ntox"))/g("toxe")/g("toxe");
    double Ae=(type>0?4.97232e-7:3.42537e-7),Be=-(type>0?7.45669e11:1.16645e12)*g("toxe");
    auto sp=[&](double v,double nn){double T=Vt*nn,x=v/T;return x>TH?v:x<-TH?T*std::log(1+MINE):T*std::log(1+std::exp(x));};
    auto tun=[&](double B,double A,double Bb,double C,double v){return cexp0(B*(A+(A*C-Bb)*v-Bb*C*v*v));};
    double Igc=Ae*W*L*tr*Vge*sp(Vge-vth0,g("nigc"))*tun(Be,g("aigc"),g("bigc"),g("cigc"),Vox);
    double T7=-g("pigcd",1)*Vde,T8=T7*T7+2e-4,T9=std::exp(T7);
    double Igcs=Igc*(T9-1+1e-4-T7)/T8,Igcd=Igc*(T7*T9-(T9-1-1e-4))/T8;
    double vfbsd=Vt*std::log(g("ngate")/g("nsd"));
    auto edge=[&](double v){double e=std::sqrt((v-vfbsd)*(v-vfbsd)+1e-4);
      return Ae*W*g("lint")*tr*v*e*tun(Be,g("aigsd"),g("bigsd"),g("cigsd"),e);};
    double Igs=edge(Vgs),Igd=edge(Vgd);
    double B2=-7.45669e11*g("toxe");
    double Igb=4.97232e-7*W*L*tr*(Vge-Vb)*(sp(-Vge+Vb+vfbzb,g("nigbacc"))*tun(B2,g("aigbacc"),g("bigbacc"),g("cigbacc"),Voa)
       +.75610*sp(Vox-g("eigbinv"),g("nigbinv"))*tun(1.31724*B2,g("aigbinv"),g("bigbinv"),g("cigbinv"),Vox));
    // charges, capmod 2, 40/60
    double Vcv; 
    if(cvcharge==0){double T0=Vt*n*g("noff"),x=(Vgst-g("voffcv"))/T0;Vcv=x>TH?Vgst-g("voffcv"):x<-TH?T0*std::log(1+MINE):T0*std::log(1+std::exp(x));}
    else Vcv=vgst(.5,g("voffcv"));
    double tox=1e8*g("toxp"),ex=(Vge-Vb-vfbzb)/tox*acde,Tc=ldeb*cexp0(ex),lk=1e-3*g("toxp"),w3=ldeb-Tc-lk;
    Tc=ldeb-.5*(w3+std::sqrt(w3*w3+4*lk*ldeb));
    double C0=W*L*es*coxp/(es+coxp*Tc);
    double Qac=C0*(Vfe-vfbzb),tt=Vge-Vfe-Vb-Vcv,Qsb=C0*k1*((tt<0?hk+tt/k1:std::sqrt(hk*hk+tt))-hk);
    double Dl=Vt*std::log(1+(2*k1*sphi+Vcv)*Vcv/(g("moin")*Vt*k1*k1)),Vg=Vcv-Dl;
    {double x=Vg-1e-3;Vg=.5*(x+std::sqrt(x*x+4e-3*Vcv));}
    double C1=W*L*cen(Vcv),Acv=A0*abcv,Vs2=Vg/Acv,Vc=smin(Vs2,Vds,.02);
    double x0=Acv*Vc,den=12*(Vg-.5*x0+1e-20),r3=x0/den;
    double Qg=gateform?C1*(Vg-x0*(.5-r3)):C1*(Vg-Vc*(.5-r3)),Qb=C1*(1-Acv)*(.5*Vc-x0*Vc/den),d1=den/12;
    double Qs=-.5*C1/(d1*d1)*(Vg*(2*x0*x0/3+Vg*(Vg-4*x0/3))-2*x0*x0*x0/15),Qd=-(Qg+Qb+Qs);
    Qg+=Qac+Qsb;Qb-=Qac+Qsb;
    if(rev)std::swap(Qs,Qd);
    // to physical terminals
    auto ov=[&](double v){double a0=v+.02,a2=.5*(a0-std::sqrt(a0*a0+.08)),cl=W*g("cgdl"),ck=g("ckappad");
      return W*(g("cgdo")+cf)*v+cl*v-cl*(a2+.5*ck*(std::sqrt(1-4*a2/ck)-1));};
    double qgd=ov(vg-vd),qgs=ov(vg-vs),qgb=g("cgbo")*L*(vg-vb);
    auto jq=[&](double v,double cb,double cs,double cg){ // charge on bulk side, v=Vbx
      if(v<0){double r=1-v;return cb*(1-std::pow(r,1-g("mjd")))/(1-g("mjd"))+(cs+cg)*(1-std::pow(r,1-g("mjswd")))/(1-g("mjswd"));}
      return v*(cb+cs+cg)+v*v*(.5*cb*g("mjd")+.5*(cs+cg)*g("mjswd"));};
    double AD=1e-13,PD=1.3e-6-WJ,AS=1.1e-13,PS=1.2e-6-WJ;
    double qbd=jq(vb-vd,g("cjd")*AD,g("cjswd")*PD,g("cjswgd")*WJ),qbs=jq(vb-vs,g("cjs")*AS,g("cjsws")*PS,g("cjswgs")*WJ);
    double Isd=AD*g("jsd")+PD*g("jswd")+WJ*g("jswgd"),Iss=AS*g("jss")+PS*g("jsws")+WJ*g("jswgs");
    double ibd=Isd*(std::exp((vb-vd)/Vt)-1),ibs=Iss*(std::exp((vb-vs)/Vt)-1);
    Out o;
    o.q[0]=1e15*(Qd-qgd-qbd);o.q[1]=1e15*(Qg+qgd+qgs+qgb);o.q[2]=1e15*(Qs-qgs-qbs);o.q[3]=1e15*(Qb-qgb+qbd+qbs);
    double iD=Id+Isub+Igidl-Igcd-Igd,iS=-Id+Igisl-Igcs-Igs,iG=Igcs+Igcd+Igs+Igd+Igb,iB=-Isub-Igidl-Igisl-Igb;
    if(rev)std::swap(iD,iS);
    iD-=ibd;iS-=ibs;iB+=ibd+ibs;
    o.i[0]=1e3*iD;o.i[1]=1e3*iG;o.i[2]=1e3*iS;o.i[3]=1e3*iB;
    return o;
  }
  Out eval(double vd,double vg,double vs,double vb)const{ // physical voltages
    if(type>0)return nform(vd,vg,vs,vb);
    Out o=nform(-vd,-vg,-vs,-vb);for(int k=0;k<4;k++){o.q[k]=-o.q[k];o.i[k]=-o.i[k];}return o;
  }
};
