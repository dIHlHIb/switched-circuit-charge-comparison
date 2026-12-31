"""Second check of hold decisions with unbounded integers. Decimal comparison
of the kernel costs is a separate regression test, not a directed bound."""
from pathlib import Path
from decimal import Decimal as D, getcontext
from fractions import Fraction
from functools import lru_cache
from math import floor,ceil
import struct
from faces import classify
if not __debug__: raise RuntimeError("enable assertions")
getcontext().prec=72
Q=2**42
root=Path("results")

@lru_cache(None)
def direct(x,y,a,b):
    if not x: return D(0)
    a,b=D(a)/1000,D(b)/1000
    u,v=(-10*b).exp(),(-10*a).exp()
    X,Y=x/(1-u),y/(1-v)
    if not y: return X
    if a>b:
        t=max(D(0),(Y*a/(X*b)).ln()/(a-b))
        return X*(-b*t).exp()-Y*(-a*t).exp()
    if a==b: return max(D(0),X-Y)
    if x<=y: return D(0)
    last=(D(x)/y).ln()/(b-a)
    n=ceil(last/10)
    return X*(1-u**n)-Y*(1-v**n)

def read(base):
    levels=list(map(int,(root/(base+".K")).read_text().split()))
    p=[]; links=[]
    with (root/(base+".links")).open() as f:
        assert int(next(f))==len(levels)==144
        for _ in levels:
            a,b,t,c,n=map(int,next(f).split())
            assert abs(a)+abs(b)==4 and t>0
            p.append((a,b,t,c))
            links.append([tuple(map(int,next(f).split())) for _ in range(n)])
        assert not f.read().strip()
    multipliers=D(base)*Q
    for (a,b,t,c),group in zip(p,links):
        assert c+ D("1e-35") >= multipliers*direct(4,0,t,t)
        for j,m,n,h in group:
            assert m>0 and n>0 and 0<=j<len(p)
            a1,b1,t1,_=p[j]
            z=direct(n*abs(a1),m*abs(a),t,t1)+direct(n*abs(b1),m*abs(b),t,t1)
            assert D(h)+D("1e-35")>=multipliers*z,(a,b,a1,b1,t,t1,m,n)
    return levels,p,links

def audit(base):
    k,faces,links=read(base)
    def tobox(a,b,c,d):
        assert a<=b and c<=d
        return floor(Q*a),ceil(Q*b),floor(Q*c),ceil(Q*d)
    def sup(a,b,z):
        return a*z[int(a>0)]+b*z[2+int(b>0)]
    with (root/"hold.grid").open("rb") as file:
        def numbers(n):
            return struct.unpack("<%dd"%n,file.read(n*8))
        side,supply,off,_,_,inv,_,_=numbers(8)
        assert side==252 and inv>0 and supply>=Fraction(56,100) and off>=Fraction(3,100)
        start=tobox(*numbers(4))
        for (a,b,_,_),lim in zip(faces,k): assert sup(a,b,start)<=lim
        N=int(side)
        x=[numbers(2) for i in range(N)]
        assert all(a<b for a,b in x) and all(u[1]==v[0] for u,v in zip(x,x[1:]))
        assert x[0][0]<-.00025 and x[-1][1]>.00025
        active=skips=flows=matches=0
        excess=10**80
        worst=-10**80
        for t in range(N*N):
            z=tobox(*numbers(4))
            f=tobox(*numbers(4))
            low=[]
            for i,(a,b,_,cap) in enumerate(faces):
                low.append(-sup(-a,-b,z)-k[i])
                if low[-1]>cap+1: break
            else:
                active+=1
                u,v=divmod(t,N)
                assert 0<min(u,v) and max(u,v)<N-1 and x[max(u,v)][1]<Fraction(28,100)
                for i,(a,b,tau,_) in enumerate(faces):
                    high=sup(a,b,z)-k[i]
                    kind,margin=classify(high,1000*sup(a,b,f),tau,links[i],low)
                    if kind=="below": skips+=1
                    elif kind=="flow":
                        worst=max(worst,-margin)
                        flows+=1
                    elif kind=="link":
                        matches+=1
                        excess=min(excess,margin)
                    else: raise AssertionError(("unproved",u,v,i,high,-margin))
        assert not file.read()
    totals=[active,len(faces),skips,flows,matches,worst,excess]
    assert totals==list(map(int,(root/(base+".counts")).read_text().split()))
    print("Unbounded integer replay",totals)
    print("72-digit independent regression check of",sum(map(len,links)),"kernel costs passed")
if __name__=="__main__": audit("0.122875")
