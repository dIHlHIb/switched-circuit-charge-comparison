// Compare the independent evaluator with the exported interval table of the NOR certificate.
#include "bsim.hpp"
int main(int c,char**v){auto P=readCard(v[1]);
 for(int cv:{1,0}){Mos m[2]={Mos(P[0],1,cv),Mos(P[1],-1,cv)};
  std::ifstream in(v[2]);long n=0,bad[4]={},tot=0;double worst[4]={};double wa[4][6];
  double a[22];
  while([&]{for(double&x:a)if(!(in>>x))return false;return true;}()){
   int p=a[0];double V=a[1]/1e3;++n;
   for(int i=0;i<=2;i++)for(int j=0;j<=2;j++){double d=(a[2]+(a[3]-a[2])*i/2)/1e3,g=(a[4]+(a[5]-a[4])*j/2)/1e3;
    Out o=m[p].eval(d,g,p?V:0,p?V:0);double z[4]={o.q[0],-o.i[0],o.q[1],-o.i[1]};int col[4]={6,8,14,16};
    ++tot;for(int k=0;k<4;k++){double lo=a[col[k]]/1e9,hi=a[col[k]+1]/1e9;double e=std::max(lo-z[k],z[k]-hi);
      if(e>1e-9)bad[k]++;if(e>worst[k]){worst[k]=e;double t[6]={(double)p,d,g,z[k],lo,hi};std::copy(t,t+6,wa[k]);}}}}
  printf("cvcharge %d: %ld table entries, %ld points\n",cv,n,tot);
  const char*nm[4]={"QD","ID into node","QG","IG into node"};
  for(int k=0;k<4;k++){printf("  %-13s outside %ld worst %.3g",nm[k],bad[k],worst[k]);if(worst[k]>0)printf("  at pol %.0f D %.4f G %.4f mine %.8g table [%.8g,%.8g]",wa[k][0],wa[k][1],wa[k][2],wa[k][3],wa[k][4],wa[k][5]);puts("");}
 }}
