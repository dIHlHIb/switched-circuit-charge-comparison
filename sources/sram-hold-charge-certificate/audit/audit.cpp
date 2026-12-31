// Independent audit of a certificate: it repeats the barrier DECISION with its
// own kernel sums and no code from src/. It does not recompute the tile
// enclosures of charge and current; it takes them from the checker.
// Ordinary floating point (long double, which is plain double on some machines)
// with a fixed 1e-12 allowance instead of directed rounding.
//
//   audit <dump prefix> <B_fC> [factor]
// B is taken from the command line, not from the dump. Exit 0 only if every
// condition holds for factor*B.
#include "cert.hpp"
using L=long double;
L sup(L x,L lq,L y,L lp,L s0,L s1){auto g=[&](L s){return x*expl(-lq*s)-y*expl(-lp*s);};
 L m=std::max(g(s0),g(s1));if(lp!=lq&&x>0&&y>0){L s=logl(y*lp/(x*lq))/(lp-lq);if(s>s0&&s<s1)m=std::max(m,g(s));}return std::max<L>(0,m);}
L link(const FaceD&p,const FaceD&q,L c){L r=0;for(int i=0;i<2;i++){L x=fabsl(i?q.b:q.a),y=c*fabsl(i?p.b:p.a);
  for(int j=0;j<400;j++)r+=sup(x,q.l,y,p.l,10*j,10*j+10);r+=x*expl(-4000*(L)q.l)/(1-expl(-10*(L)q.l));}return r;}
int main(int c,char**v){if(c<3){puts("usage: audit prefix B [factor]");return 2;}
 Cert g(v[1]);g.B=atof(v[2])*(c>3?atof(v[3]):1.);int m=g.p.size();const L e=1e-12L;
 if(!(g.B>0)||m==0||g.n<3){puts("bad input");return 2;}
 for(int i=1;i<g.n;i++)if(g.xl[i]!=g.xh[i-1]){puts("GAP");return 1;}
 std::vector<L> cap(m);bool ok=true;L startSlack=9;
 for(int j=0;j<m;j++){auto&p=g.p[j];cap[j]=(fabsl(p.a)+fabsl(p.b))/(1-expl(-10*(L)p.l));
  L s=0;for(int i=0;i<2;i++){L w=i?p.b:p.a;s+=std::max(w*g.ini[i][0],w*g.ini[i][1]);}startSlack=std::min(startSlack,p.k-s);if(s+e>=p.k)ok=false;}
 std::map<std::pair<int,int>,std::vector<std::pair<L,L>>> lk;
 long kept=0,contact=0,byDrift=0,byLink=0,fail=0;L worst=-9;double mx[2]={0,0},mn[2]={0,0};
 std::vector<L> lo(m),hi(m);
 for(int i=0;i<g.n;i++)for(int k=0;k<g.n;k++){auto&t=g.t[i*g.n+k];bool out=false;
  for(int j=0;j<m&&!out;j++){auto&p=g.p[j];L a=p.a,b=p.b;
   lo[j]=std::min(a*t.z[0][0],a*t.z[0][1])+std::min(b*t.z[1][0],b*t.z[1][1])-e;hi[j]=std::max(a*t.z[0][0],a*t.z[0][1])+std::max(b*t.z[1][0],b*t.z[1][1])+e;
   if(lo[j]>p.k+g.B*cap[j]+e)out=true;}
  if(out)continue;kept++;
  mx[0]=std::max(mx[0],g.xh[i]);mx[1]=std::max(mx[1],g.xh[k]);mn[0]=std::min(mn[0],g.xl[i]);mn[1]=std::min(mn[1],g.xl[k]);
  if(!i||!k||i==g.n-1||k==g.n-1||g.xh[i]>=g.V/2||g.xh[k]>=g.V/2){fail++;continue;}
  for(int j=0;j<m;j++){auto&p=g.p[j];if(hi[j]<p.k)continue;contact++;
   L f=std::max(p.a*(L)t.f[0][0],p.a*(L)t.f[0][1])+std::max(p.b*(L)t.f[1][0],p.b*(L)t.f[1][1]);
   L r=f+p.l*(hi[j]-p.k);if(r+e<0){byDrift++;worst=std::max(worst,r);continue;}
   bool ex=false;for(int q=0;q<m&&!ex;q++)if(q!=j){if(lo[q]<=g.p[q].k)continue;auto&Q=lk[{j,q}];
    if(Q.empty()){L s[2]={p.a?fabsl(g.p[q].a/(L)p.a):0,p.b?fabsl(g.p[q].b/(L)p.b):0};for(L c:s)Q.push_back({c,link(p,g.p[q],c)*(1+1e-12L)+e});}
    for(auto&u:Q)if(lo[q]-g.p[q].k>u.first*(hi[j]-p.k)+g.B*u.second+e){ex=true;break;}}
   if(ex)byLink++;else fail++;}}
 printf("AUDIT allowance %.0Lg V %.4g offsets %.4g B %.9g faces %d kept %ld contacts %ld drift %ld (worst %.3Lg) link %ld FAIL %ld start %d slack %.3Lg box x0 [%g,%g] x1 [%g,%g]\n",e,g.V,g.w,g.B,m,kept,contact,byDrift,worst,byLink,fail,ok,startSlack,mn[0],mx[0],mn[1],mx[1]);
 return fail==0&&ok&&kept>0?0:1;}
