#pragma once
#include "enclose.hpp"
// Start set: a rectangle around the stored state on whose faces the current
// points strictly inward, so that it contains a rest state.
bool dc(Law& z,B *ini,bool log=true){
 // Inward signs for each face including the opposite receiver
 double slack=1e9;
 for(int i:{0,1})for(int sign:{-1,1}){
    B a=sign==1?ini[i].hi:ini[i].lo,r=ini[1-i];
    Row access=z.access(i,a);
    int n=max(1,int(ceil(width(r)/.002)));
    for(int j=0;j<n;j++){
        B y(j?r.lo+width(r)*j/n:r.lo,j+1<n?r.lo+width(r)*(j+1)/n:r.hi);
        auto t=z.row(i,a,y,access,.004);
        if(!t.ok)return false;
        double d=(-sign*t.f).lo;
        if(d<=0){if(log)printf("dc rejected row %d sign %d slack %.8g\n",i,sign,d);return false;}
        slack=min(slack,d);
    }
 }
 if(log)printf("DC [%.8g,%.8g] [%.8g,%.8g] slack %.7g mA\n",ini[0].lo,ini[0].hi,ini[1].lo,ini[1].hi,slack);
 return true;
}
bool init(Grid& g,B *ini){
    for(int i:{0,1})ini[i]=sym(up(.00025));
    for(int k=0;k<38;k++){
        bool valid=true;
        for(int i:{0,1})for(int s:{-1,1}){
            B x=s<0?ini[i].lo:ini[i].hi,y=ini[1-i];
            auto a=g.access(i,x);int n=max(1,(int)ceil(width(y)/.002));
            for(int l=0;l<n;l++){
                B v(l?y.lo+l*width(y)/n:y.lo,l+1<n?y.lo+(l+1)*width(y)/n:y.hi);
                auto f=g.row(i,x,v,a,.004);
                if(!f.ok||(-s*f.f).lo<=0){
                    valid=false;
                    double& d=s<0?ini[i].lo:ini[i].hi;
                    d*=1.36;
                    if(abs(d)>=g.V.lo/2)return false;
                    break;
                }
            }
        }
        if(valid)return dc(g,ini);
    }
    return false;
}
