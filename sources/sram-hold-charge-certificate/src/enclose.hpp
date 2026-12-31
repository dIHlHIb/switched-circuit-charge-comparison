#pragma once
#include "law.hpp"
#include <unordered_map>
#include <functional>
// Cell assembly and tile enclosures. Deviations x = (VDD - VQ, VQB); the sign
// of charge and current on node Q is flipped to match.
struct Term{
    B q,f,d,g;
    void include(const Term& a){q=hull(q,a.q);f=hull(f,a.f);d=hull(d,a.d);g=hull(g,a.g);}
};
struct Entry{Term t[2];bool ok=true;};
struct Row:Term{
    bool ok=true;
    void add(const Term& a,int sign){
        q=q+sign*a.q;f=f-sign*a.f;d=d+a.d;g=g-a.g;
    }
};
struct Eval{
    int misses=0;
    Entry range(int pol,Box b,bool access,int depth=0){
        Entry e;bool first=true;
        auto visit=[&](const Four& y,Box v,Point o){
            for(int i=0;i<(access?1:2);i++){
                int a=access?2:i;
                auto& q=y.q[a];
                Term t{full(q,v,o),current(y,a,full(y.core,v,o)),q.p[a],access?q.p[0]:q.p[1-i]};
                if(first)e.t[i]=t;else e.t[i].include(t);
            }
            first=false;
        };
        try{pieces(pol,b,visit);require(!first,"coverage");return e;}
        catch(runtime_error& err){
            int k=0;for(int i:{1,2})if(width(b[i])>width(b[k]))k=i;
            if(depth==12||width(b[k])<.00006){
                if(++misses<7)printf("unsupported %d %.4g %.4g %.4g %s\n",pol,b[0].mid(),b[1].mid(),b[2].mid(),err.what());
                e.ok=false;return e;
            }
            Box c=b;c[k].lo=b[k].hi=b[k].mid();
            auto a=range(pol,b,access,depth+1);if(!a.ok)return a;
            auto d=range(pol,c,access,depth+1);if(!d.ok)return d;
            for(int i:{0,1})a.t[i].include(d.t[i]);
            return a;
        }
    }
    Entry split(int pol,Box b,bool access,double maxgate=.01){
        Entry e;bool first=true;
        int nd=access?max(1,int(ceil(width(b[0])/.020001))):1;
        int ng=max(1,int(ceil(width(b[1])/maxgate-1.e-7)));
        auto part=[](B x,int j,int n){
            return B(j?x.lo+width(x)*j/n:x.lo,j+1<n?x.lo+width(x)*(j+1)/n:x.hi);
        };
        for(int j=0;j<ng;j++)for(int k=0;k<nd;k++){
            auto z=range(pol,{part(b[0],k,nd),part(b[1],j,ng),b[2]},access);
            if(!z.ok)return z;
            if(first)e=z;
            else for(int a:{0,1})e.t[a].include(z.t[a]);
            first=false;
        }
        return e;
    }
};
inline B mv(int n){return B(n)/1000;}
struct Law:Eval{
    B V,W;
    // Optional cache. Guard the endpoints of each union against the
    // requested gate interval. No unstated rounding of device arguments.
    map<tuple<int,double,double,int>,Entry> cache;
    double cacheStep=0;
    Law(int supply,int offsets):V(mv(supply)),W(sym(mv(offsets).hi)){}
    B phys(int i,B x)const{return i?x:V-x;}
    B norm(int pol,B x)const{return pol?V-x:x;}
    Row access(int i,B x){
        Row r;
        // Access transistor: drain = bit line, anywhere in [0,VDD]; gate = WL = 0
        // plus its offset; source = the storage node.
        auto e=split(0,{B(0,V.hi),W,phys(i,x)+sym(2e-12)},true);
        r.ok=e.ok;if(r.ok){r.add(e.t[0],i?1:-1);r.g=0;}
        return r;
    }
    Entry inv(int i,B x,B y,int pol,double step=.01){
        B a=norm(pol,phys(i,x))+sym(2e-12),b=norm(pol,phys(1-i,y))+W+sym(2e-12);
        if(cacheStep>0){
            int l=lround(b.lo/cacheStep),h=lround(b.hi/cacheStep);
            auto gate=[&](int j){return B(j*cacheStep,(j+1)*cacheStep)+sym(4.e-12);};
            if(l<h&&gate(l).lo<=b.lo&&gate(h-1).hi>=b.hi){
                Entry e;
                for(int j=l;j<h;j++){
                    auto key=make_tuple(pol,a.lo,a.hi,j);
                    auto it=cache.find(key);
                    if(it==cache.end())it=cache.emplace(key,range(pol,{a,gate(j),0},false)).first;
                    auto& v=it->second;
                    if(!v.ok||j==l)e=v;else for(int t:{0,1})e.t[t].include(v.t[t]);
                    if(!v.ok)return e;
                }
                return e;
            }
        }
        return split(pol,{a,b,0},false,step);
    }
    Row row(int i,B x,B y,Row r,double step=.01){
        if(!r.ok)return r;
        r.q=r.q+dec(.2)*x;r.d=r.d+dec(.2);
        for(int k:{0,1}){
            int s=(k?-1:1)*(i?1:-1);
            auto a=inv(i,x,y,k,step),b=inv(1-i,y,x,k,step);
            if(!a.ok||!b.ok){r.ok=false;return r;}
            r.add(a.t[0],s);r.add(b.t[1],s);
        }
        return r;
    }
};
struct Tile{
    B z[2],f[2]; bool ok=false;
};
struct Grid:Law{
    vector<B> x;
    int n;
    vector<Tile> table;
    double origin[2];
    B initial[2];
    double minD=100;
    int bad=0;double R,U;
    Tile& at(int i,int j){return table[i*n+j];}
    Grid(int supply,int off):Law(supply,off){}
    void build(double low,double top,double step,B *ini,bool relative=false){
        R=low;U=top;
        int a=int(ceil(-low/step)),b=int(ceil(top/step));n=a+b;
        for(int j=-a;j<b;j++)x.emplace_back(j*step,(j+1)*step);
        require(x[0].lo<=low&&x.back().hi>=top,"grid");
        vector<Row> acc[2];
        for(int i:{0,1}){
            Row init=row(i,ini[i],ini[1-i],access(i,ini[i]));
            require(init.ok,"initial domain");
            origin[i]=init.q.mid(); initial[i]=init.q-origin[i];
            for(auto r:x)acc[i].push_back(access(i,r));
        }
        stats("access");
        table.resize(n*n);
        using Pair=array<B,2>;
        vector<array<Pair,2>> jac(relative?n*n:0);
        for(int a=0;a<n;a++)for(int b=0;b<n;b++){
            auto& t=at(a,b);
            Row q[2]={acc[0][a],acc[1][b]};B y[]={x[a],x[b]};
            bool ok=q[0].ok&&q[1].ok;
            for(int i:{0,1}){
                q[i].q=q[i].q+dec(.2)*y[i];q[i].d=q[i].d+dec(.2);
                for(int k:{0,1}){
                    auto e=inv(i,y[i],y[1-i],k);
                    ok=ok&&e.ok;
                    if(!e.ok)continue;
                    int s=(i?1:-1)*(k?-1:1);
                    q[i].add(e.t[0],s);q[1-i].add(e.t[1],-s);
                }
            }
            for(int i:{0,1}){
                if(relative)jac[a*n+b][i]={q[i].d,q[i].g};
                t.f[i]=q[i].f;t.z[i]=q[i].q-origin[i];
                double d=(q[i].d-q[i].g.mag()).lo;
                if(ok)minD=min(minD,d);
                ok=ok&&d>0;
            }
            t.ok=ok;bad+=!ok;
        }
        if(relative&&!bad){
            // H(x,delta,BL) - H(0,delta,BL=0). BL may vary freely.
            require(a>0&&a<n,"relative geometry");
            for(int r:{0,1}){
                auto v=split(0,{B(0,V.hi),W,phys(r,0)+sym(2e-12)},true,.005);
                require(v.ok,"access reference");
                B spread=(r?1:-1)*v.t[0].g*B(0,V.hi);
                Row start=row(r,ini[r],ini[1-r],access(r,ini[r]));
                require(start.ok,"relative init");
                initial[r]=spread+start.d*ini[r]+start.g*ini[1-r];
                // Integrate Jacobian bounds along both rectangular paths.
                auto slope=[&](int i,int j,int axis){return jac[i*n+j][r][axis==r?0:1];};
                for(int axis:{0,1}){
                    vector<B> through(n);
                    auto walk=[&](auto f){
                        for(int sign:{-1,1}){
                            B z=0;
                            for(int i=sign>0?a:a-1;0<=i&&i<n;i+=sign){
                                B dz=sign*(B(x[i].hi)-x[i].lo)*f(i,z,true);
                                f(i,hull(z,z+dz),false);z=z+dz;
                            }
                        }
                    };
                    walk([&](int i,B y,bool sample){
                        if(sample)return axis?slope(a,i,1):slope(i,a,0);
                        through[i]=y;return B(0);
                    });
                    for(int i=0;i<n;i++)walk([&](int j,B y,bool sample){
                        if(sample)return axis?slope(j,i,0):slope(i,j,1);
                        auto& q=(axis?at(j,i):at(i,j)).z[r];
                        B bound=spread+through[i]+y;
                        q=axis?meet(q,bound):bound;
                        return B(0);
                    });
                }
            }
        }
        printf("grid %d tiles %d invalid %d unsupported %d minSlack %.8g init %.8g %.8g offsets %.8g\n",n,n*n,bad,misses,minD,initial[0].mag(),initial[1].mag(),W.hi);
        stats("grid");
    }
};
