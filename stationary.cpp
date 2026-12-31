// The same active-slab implication as synth.py for a stationary polytope.
// Dyadic rounding is only at the input. Every subsequent comparison is integer.
#include <iostream>
#include <algorithm>
#include <array>
#include <iomanip>
#include <cmath>
#include <fstream>
#include <stdexcept>
#include <vector>
using namespace std;
using I=long long;
constexpr I S=1LL<<42;
void check(bool ok){ if(!ok) throw runtime_error("invalid record"); }
struct Range { I l,h; };
using Box=array<Range,2>;
struct Tile{Box q,f;};
struct Link{int j,m,n; I cost;};
struct Face{
    int a,b,r;
    I cap;
    vector<Link> links;
    I top(const Box& z,int dir=1)const{
        auto u=[](I k,Range x){return k*(k<0?x.l:x.h);};
        return u(dir*a,z[0])+u(dir*b,z[1]);
    }
};
I floorDiv(I x,I y){return x/y-(x%y<0);}
int main(int argc,char**argv){
    check(argc==5 || argc==6);
    ifstream grid(argv[1],ios::binary), data(argv[2]);
    auto d=[&](){
        double x;grid.read((char*)&x,sizeof x);
        check(bool(grid)&&isfinite(x)&&abs(x)<1000);
        return x;
    };
    auto interval=[&](){
        double a=d(),b=d();check(a<=b);
        return Range{I(floor(a*S)),I(ceil(b*S))};
    };
    double z=d(); int N=int(z);check(N==z && N==252);
    check(d()>=.56 && d()>=.03);d();d();check(d()>0);d();d();
    Box init{interval(),interval()};
    vector<double> ends;
    double prev=0;
    for(int i=0;i<N;i++){
        double x=d(),y=d();check(x<y&&(!i||prev==x));
        if(i==0)check(x<-.001);
        prev=y;ends.push_back(y);
    }
    check(prev>.001);
    vector<Tile> tiles;
    for(int i=0;i<N*N;i++)
        tiles.push_back({{interval(),interval()},{interval(),interval()}});
    int M;data>>M;check(M>0&&M<=200);
    vector<Face> p(M);
    vector<I> k;
    for(auto& v:p){
        int n; data>>v.a>>v.b>>v.r>>v.cap>>n;
        check(data && abs(v.a)+abs(v.b)==4 && v.r>0 && v.r<400 &&
              v.cap>=0 && v.cap<100*S && 0<=n&&n<=500);
        while(n--){
            Link w;data>>w.j>>w.m>>w.n>>w.cost;
            check(data && w.j>=0 && w.j<M && 0<w.m && w.m<=4 && 0<w.n &&
                  w.n<=4 && w.cost>=0 && w.cost<100*S);
            v.links.push_back(w);
        }
        k.push_back(v.top(init));
        check(abs(k.back())<20*S);
    }
    // A separate pass checks the exact inequalities, including collar 1.
    bool audit=argc==6;
    if(audit){
        ifstream levels(argv[5]);
        for(auto &v:k){ I a;levels>>a;check(levels&&a>=v&&a<=20*S);v=a; }
    }
    vector<I> lo(M);
    for(int it=0;it<=250;it++){
        vector<I> next=k;
        long kept=0, clears=0, drifts=0, links=0;
        I worst=-(1LL<<61),gap=1LL<<61;
        double x=-1,y=-1;
        for(int t=0;t<N*N;t++){
            auto& row=tiles[t];bool retained=true;
            for(int i=0;i<M;i++){
                lo[i]=-p[i].top(row.q,-1);
                if(lo[i]>k[i]+p[i].cap+1){retained=false;break;}
            }
            if(!retained)continue;
            ++kept;
            int u=t/N,v=t%N;
            x=max(x,ends[u]);y=max(y,ends[v]);
            if(!u||!v||u==N-1||v==N-1||max(x,y)>=.279999){
                cout<<"UNRESOLVED edge tile "<<u<<","<<v<<" sweep "<<it<<"\n";
                return 2;
            }
            for(int i=0;i<M;i++){
                auto& f=p[i];
                I hi=f.top(row.q);
                if(hi<k[i]){++clears;continue;}
                I rate=f.top(row.f);
                I drift=1000*rate+f.r*(hi-k[i]);
                if(drift<=0){worst=max(worst,drift);++drifts;continue;}
                I need=min(hi+1,hi-floorDiv(-1000*rate,f.r));
                bool impossible=false;
                for(auto w:f.links){
                    I excess=w.n*(lo[w.j]-k[w.j]-1)-w.m*(hi-k[i])-w.cost;
                    if(excess>0){impossible=true;gap=min(gap,excess);break;}
                    if(!audit)need=min(need,k[i]+floorDiv(-excess,w.m)+1);
                }
                if(impossible){++links;continue;}
                if(audit){
                    cout<<"UNRESOLVED tile "<<u<<","<<v<<" face "<<i<<" drift "<<drift<<"\n";
                    return 2;
                }
                next[i]=max(next[i],need);
            }
        }
        if(audit || next==k){
            check(kept>0 && clears+drifts+links==kept*M);
            cout<<(audit?"checked":"synthesized")<<" sweep "<<it<<" tiles "<<kept<<" xmax "<<x<<" ymax "<<y
                <<" below "<<clears<<" drift "<<drifts<<" linked "<<links
                <<" worst_scaled "<<worst<<" least_link_gap "<<gap<<"\n";
            if(!audit){
                ofstream levels(argv[3]);for(auto v:k)levels<<v<<"\n";check(bool(levels));
            }else{
                ofstream result(argv[4]);result<<kept<<" "<<M<<" "<<clears<<" "<<drifts<<" "<<links<<" "<<worst<<" "<<gap<<"\n";
            }
            return 0;
        }
        k=next;for(I v:k)check(v<=20*S);
    }
    cout<<"UNRESOLVED iteration limit\n";
    return 2;
}
