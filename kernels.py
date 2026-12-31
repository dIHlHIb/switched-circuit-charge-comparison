"""Exact rational bounds for pairs of exponential histories on a 10 ps window.
All rates in milli/ps. q and p components scaled to integers by caller."""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
import itertools
S=1<<42
T=1<<68

@lru_cache(None)
def decay(a):
    # Bound exp(-a/100) by reciprocating a finite series for exp(+a/100).
    x=F(a,100)
    assert 0<x<=4
    t=y=F(1)
    for i in range(1,49):
        t=t*x/i
        y+=t
    lo=1/(y+t*x/(49-x))
    hi=1/y
    return F(int(T*lo),T), F(ceil(T*hi),T)

@lru_cache(None)
def peak(x,y,a,b):
    # sup_{s>=0} x/(1-exp(-bW))*r^b - y/(1-exp(-aW))*r^a,
    # r=exp(-s/1000). Round the stationary interval out on a dyadic mesh.
    X=x/(1-decay(b)[1])
    Y=y/(1-decay(a)[0])
    if b*X>=a*Y: return X-Y
    left,right=0,1<<50
    v=b*X/(a*Y)
    while left+1<right:
        mid=(left+right)//2
        if mid**(a-b)*v.denominator<=v.numerator<<(50*(a-b)):
            left=mid
        else: right=mid
    ans=X*F(right,1<<50)**b-Y*F(left,1<<50)**a
    return F(ceil(ans*T),T)

@lru_cache(None)
def bound(x,y,a,b):
    """Kernel x exp(-bt/1000) minus y exp(-at/1000)."""
    if x==0: return F(0)
    if y==0: return x/(1-decay(b)[1])
    if a==b: return max(0,x-y)/(1-decay(b)[1])
    if a>b: return peak(x,y,a,b)
    # Positive part decreases, so the near endpoint suffices.
    if y>=x: return F(0)
    u,v=decay(b)[1],decay(a)[0]
    n=0
    while n<200 and x*u**n>y*v**n: n+=1
    # If not yet zero, pay the entire positive tail.
    return x*(1-u**n)/(1-u)-y*(1-v**n)/(1-v)+(x*u**n/(1-u) if n==200 else 0)

def constants(budget,filename):
    ps=[]
    for k in range(4):
        for s,r in itertools.product([1,-1],repeat=2):
            p=(s*(4-k),r*k) if k or r>0 else (0,4*s)
            for a in [15,23,35,50,73,108,150,220,320]: ps.append((p,a))
    assert len(set(ps))==144
    with open(filename,"w") as out:
        print(len(ps),file=out)
        for i,(p,a) in enumerate(ps):
            links=[]
            for j,(q,b) in enumerate(ps):
                if j==i: continue
                for c in sorted({F(abs(x),abs(y)) for y,x in zip(p,q) if x*y}):
                    m,n=c.numerator,c.denominator
                    cost=sum(bound(n*abs(x),m*abs(y),a,b) for y,x in zip(p,q))
                    if cost>=n*bound(4,0,b,b): continue
                    links.append((j,m,n,ceil(budget*S*cost)))
            print(*p,a,ceil(budget*S*bound(4,0,a,a)),len(links),file=out)
            for v in links: print(*v,file=out)
if __name__=="__main__":
    import sys
    constants(F(sys.argv[1]),sys.argv[2])
