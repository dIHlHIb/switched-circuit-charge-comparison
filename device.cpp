// Line protocol. Polarity, supply mV, D and G closed intervals in mV.
// S and B tied to the appropriate rail. Terminal signs are physical,
// current positive INTO the circuit node. Scaling by 1e9 is outward.
#include "law.hpp"
#include <iomanip>
struct Bounds {
    B q[2], f[2], jac[2][2];
    bool empty=true;
    void add(const Four& t, Box box, Point o, int sign) {
        auto join=[&](B& a, B b){a=empty?b:hull(a,b);};
        for(int i:{0,1}){
            join(q[i], sign*full(t.q[i],box,o));
            join(f[i], -sign*current(t,i,full(t.core,box,o)));
            for(int j:{0,1}) join(jac[i][j],t.q[i].p[j]);
        }
        empty=false;
    }
    void cover(int p,Box b,int depth=0) {
        int j=width(b[1])>width(b[0]);
        if(width(b[j])<=.010001){
            try {
                auto take=[&](const Four& t, Box v, Point o){add(t,v,o,p?-1:1);};
                pieces(p,b,take);
                return;
            } catch(const runtime_error& e) {if(depth>=16) throw;}
        }
        require(depth<16,"subdivision exhausted");
        Box a=b;
        a[j].hi=b[j].lo=b[j].mid();
        cover(p,a,depth+1);
        cover(p,b,depth+1);
    }
    void write(){
        require(!empty,"no branch");
        auto put=[](B v){
            v=v*1e9;
            require(v.mag()<9e15,"output range");
            cout<<(long long)floor(v.lo)<<" "<<(long long)ceil(v.hi)<<" ";
        };
        for(int i:{0,1}) {put(q[i]);put(f[i]);put(jac[i][0]);put(jac[i][1]);}
        cout<<"\n";
    }
};
int main(){
    int p,v,d,e,g,h;
    while(cin>>p>>v>>d>>e>>g>>h){
        try {
            require((p==0||p==1)&&d<=e&&g<=h,"terminal");
            auto norm=[&](int a,int b){return (p?B(v-b,v-a):B(a,b))/1000;};
            Bounds z;
            z.cover(p,{norm(d,e),norm(g,h),0});
            z.write();
        }catch(const exception& err){
            cerr<<"rejected D "<<d<<".."<<e<<" G "<<g<<".."<<h<<" : "<<err.what()<<"\n";
            return 1;
        }
    }
}
