#pragma once
#include "enclose.hpp"
// family/linkCap: faces and the common-history constants (trusted).
// propose: looks for face levels K (UNTRUSTED search).
// audit: decides, with outward arithmetic, whether the faces prove budget b.
struct Link{int j;double c,h;};
struct Face{
    double a,b,l,k,cap;
    vector<Link> links;
    B dot(const B *z)const{return a*z[0]+b*z[1];}
};
using Set=vector<Face>;
struct Pt{
    B z[2],f[2];double x,y;bool edge;
};
struct Chart{
 vector<Pt> tiles;B initial[2];
 Chart(Grid &g){
    require(!g.bad,"coverage");
    for(int i:{0,1})initial[i]=g.initial[i];
    for(int i=0;i<g.n;i++)for(int j=0;j<g.n;j++){
        auto &q=g.at(i,j);
        double x=g.x[i].hi,y=g.x[j].hi;
        bool edge=!i||!j||i==g.n-1||j==g.n-1||max(x,y)>=(g.V/2).lo;
        tiles.push_back({{q.z[0],q.z[1]},{q.f[0],q.f[1]},x,y,edge});
    }
 }
};
B gain(double l){return inv(1-ex(-10*B(l)));}
double linkCap(const Face& p,const Face& q,double c,bool absolute){
 // Bound sums of suprema of the difference of kernels on 10 ps windows.
 B total=0;
 for(int i:{0,1}){
    double u=i?p.b:p.a,v=i?q.b:q.a;
    if((absolute?u*v==0:u*v<=0)||c==0){total=total+abs(v)*gain(q.l);continue;}
    B x=abs(v),y=B(c)*abs(u);
    if(p.l==q.l){total=total+max(0.,(x-y).hi)*gain(q.l);continue;}
    if(p.l<q.l){ // maximum positive value at left
        for(int t=0;t<100;t+=10){
            B d=x*ex(-t*B(q.l))-y*ex(-t*B(p.l));
            if(d.hi<=0)break;
            total=total+d.hi;
            if(t==90)total=total+x*ex(-100*B(q.l))*gain(q.l);
        }
    }else{
        B t=ln(y*p.l/(x*q.l))/(B(p.l)-q.l);
        B peak=x*ex(-q.l*t)-y*ex(-p.l*t);
        for(int i=0;i<100;i+=10){
            if(t.hi<i){total=total+x*ex(-i*B(q.l))*gain(q.l)-y*ex(-i*B(p.l))*gain(p.l);break;}
            B h=t.lo>i+10?x*ex(-(i+10)*B(q.l))-y*ex(-(i+10)*B(p.l)):peak;
            total=total+max(0.,h.hi);
            if(i==90)total=total+x*ex(-100*B(q.l))*gain(q.l);
        }
    }
 }
 return total.hi;
}
Set family(int m,vector<double> L,int links){
 bool absolute=links>=3;
 Set p;
 for(int k=0;k<m;k++)for(int s:{1,-1})for(int r:{1,-1}){
    double a=1.-double(k)/m,b=1.-a;
    if(k==0&&r<0){a=0;b=1;b=s;p.push_back({0,b,L[0],0,0,{}});
        for(int t=1;t<(int)L.size();t++)p.push_back({0,b,L[t],0,0,{}});
        continue;}
    for(double l:L)p.push_back({a*s,b*r,l,0,0,{}});
 }
 for(auto& v:p)v.cap=((B(abs(v.a))+abs(v.b))*gain(v.l)).hi;
 for(auto& v:p){
    if(!links)continue;
    for(int j=0;j<(int)p.size();j++){
        const auto& q=p[j];
        if(&v==&q||(links==1&&v.l!=q.l))continue;
        vector<double> vals;
        if(absolute?q.a*v.a!=0:q.a*v.a>0)vals.push_back(abs(q.a/v.a));
        if((absolute?q.b*v.b!=0:q.b*v.b>0)&&(vals.empty()||vals[0]!=abs(q.b/v.b)))vals.push_back(abs(q.b/v.b));
        for(double c:vals){
            double h=linkCap(v,q,c,absolute);
            if(h<q.cap||h<1.5)v.links.push_back({j,c,h});
        }
    }
 }
 return p;
}
double fast(double a,double b,const B *x){return a*(a>0?x[0].hi:x[0].lo)+b*(b>0?x[1].hi:x[1].lo);}
bool propose(Chart& g,Set& p,double b,bool verbose=false){
 int m=p.size();
 for(auto& v:p)v.k=max(0.,v.dot(g.initial).hi)+2e-9;
 vector<double> low(m),K(m);
 for(int it=0;it<130;it++){
    for(int j=0;j<m;j++)K[j]=p[j].k;
    int cnt=0;double x=0,y=0;
    for(auto& t:g.tiles){
        bool out=false;
        for(int j=0;j<m;j++){
            auto& v=p[j];
            low[j]=-fast(-v.a,-v.b,t.z);
            if(low[j]>v.k+b*v.cap+1e-10){out=true;break;}
        }
        if(out)continue;
        ++cnt;
        x=max(x,t.x);y=max(y,t.y);
        if(t.edge){if(verbose)printf("edge %.6g %.6g iteration %d\n",t.x,t.y,it);return false;}
        for(int j=0;j<m;j++){
            auto& v=p[j];
            double z=fast(v.a,v.b,t.z);
            if(z+1.e-9<K[j])continue;
            double c=z+min(0.,fast(v.a,v.b,t.f)/v.l);
            if(c+1.e-9<K[j])continue;
            for(auto& w:v.links){
                double f=low[w.j]-p[w.j].k-b*w.h;
                if(f>0)c=min(c,z-f/w.c);
                if(c+1.e-9<K[j])break;
            }
            K[j]=max(K[j],c+1.e-9);
        }
    }
    if(verbose)printf("step %d %d %.5g %.5g k %.6g %.6g\n",it,cnt,x,y,K[0],K[1]);
    bool same=true;
    for(int j=0;j<m;j++)if(K[j]>p[j].k){p[j].k=K[j];same=false;}
    if(same)return true;
 }
 return false;
}
bool audit(const Chart& g,const Set& p,double b,bool verbose=true){
 B budget=b==0?B(0):dec(b);require(b>=0,"negative budget");
 int m=p.size();vector<double> limit(m);vector<B> z(m);
 for(int j=0;j<m;j++){
    const auto& v=p[j];
    if(v.dot(g.initial).hi>=v.k)return false;
    limit[j]=(v.k+budget*v.cap).hi;
 }
 int cnt=0;double x=0,y=0,maxrate=-1e30;
 for(auto& t:g.tiles){
    bool out=false;
    for(int j=0;j<m;j++){
        const auto& v=p[j];
        z[j]=v.dot(t.z);
        if(z[j].lo>limit[j]){out=true;break;}
    }
    if(out)continue;
    ++cnt;
    x=max(x,t.x);y=max(y,t.y);
    if(t.edge)return false;
    for(int j=0;j<m;j++){
        const auto &v=p[j];
        if(z[j].hi<v.k)continue;
        double rate=(v.dot(t.f)+v.l*(z[j]-v.k)).hi;
        if(rate>=0){
            bool exclude=false;
            for(auto &w:v.links){
                if((z[w.j]-p[w.j].k-w.c*(z[j]-v.k)-budget*w.h).lo>0){exclude=true;break;}
            }
            if(!exclude)return false;
        }else maxrate=max(maxrate,rate);
    }
 }
 if(verbose)printf("certificate %.10g faces %d kept %d xmax %.7g %.7g max_rate %.8g\n",b,m,cnt,x,y,maxrate);
 return true;
}
