"""Compile small, finite circuit descriptions to signed charge and current boxes.
mV, fF, ps. Stored fC and mA are rounded out to multiples of 10^-9."""
from fractions import Fraction as Q
from itertools import product
import json, subprocess

S = 10**9
def amount(x):
    q = Q(x)*S
    if q.denominator!=1 or q<0: raise ValueError(f"bad magnitude {x}")
    return int(q)

def parts(span):
    lo,hi,*cut = span
    if not 0<lo<=hi: raise ValueError("nonpositive load")
    if not cut or lo==hi: return [(lo,hi)]
    if len(cut)!=1 or cut[0]<=0: raise ValueError("load grid")
    return [(x,min(x+cut[0],hi)) for x in range(lo,hi,cut[0])]

def add(a,b):
    return (a[0]+b[0],a[1]+b[1])
def neg(a):
    return (-a[1],-a[0])
def mul(a,b):
    v=[x*y for x in a for y in b]
    return (min(v),max(v))
def support(v):
    return (v[1],-v[0])
def pinset(d,ph):
    return d["idle"] if ph["pins"]=="idle" else ph["pins"]

def oracle(d,run,cache):
    # The cache stores only the public interface to the device evaluator.
    keys=sorted(set(run))
    unknown=[k for k in keys if k not in cache]
    if unknown:
        answer=subprocess.run(["build/device"],check=True,capture_output=True,text=True,
            input="".join(" ".join(map(str,k))+"\n" for k in unknown))
        lines=answer.stdout.splitlines()
        if len(unknown)!=len(lines): raise ValueError("incomplete device answer")
        for k,line in zip(unknown,lines):
            t=list(map(int,line.split()))
            if len(t)!=16 or any(a>b for a,b in zip(t[::2],t[1::2])): raise ValueError(k)
            cache[k]=list(zip(t[::2],t[1::2]))

def compile_grid(d,cache):
    names=list(d['nodes'])
    index={n:i for i,n in enumerate(names)}
    low,high=d['domain']
    h=d['spacing']
    assert names and -200<=low<high<=1500 and h>0 and 0<d['supply']<=1200
    edges=[(v,min(v+h,high)) for v in range(low,high,h)]
    if len(edges)**len(names)>150000: raise ValueError("grid limit, use a coarser grid")
    def terms(box,pins):
        for kind,node,gate,m in d['devices']:
            assert kind in ('n','p') and 0<=m<=200 and node in index
            a=index[node]
            g=index.get(gate)
            l,r=box[g] if g is not None else pins[gate]
            assert -500<=l<=r<=1800
            key=(int(kind=='p'),d['supply'],*box[a],l-m,r+m)
            assert all(type(i)==int for i in key)
            yield a,g,key
    groups={}
    def register(p):
        assert set(p).isdisjoint(index)
        k=json.dumps(p,sort_keys=True)
        return groups.setdefault(k,len(groups))
    register(d['idle'])
    seq={label:[register(pinset(d,p)) for p in phases] for label,phases in d['cases'].items()}
    grids=[]
    for mode in groups:
        pins=json.loads(mode)
        oracle(d,(k for box in product(edges,repeat=len(names)) for _,_,k in terms(box,pins)),cache)
        raw=[]
        for box in product(edges,repeat=len(names)):
            n=len(box)
            z=[(0,0)]*n
            f=[(0,0)]*n
            jac=[[(0,0)]*n for _ in names]
            for a,g,k in terms(box,pins):
                val=cache[k]
                for i,off in ((a,0),(g,4)):
                    if i is None: continue
                    z[i]=add(z[i],val[off])
                    f[i]=add(f[i],val[off+1])
                    jac[i][a]=add(jac[i][a],val[off+2])
                    if g is not None: jac[i][g]=add(jac[i][g],val[off+3])
            for u,v,c in d.get("caps",[]):
                # Fixed mutual capacitor.
                w=amount(c)
                for i,j in ((index[u],index[v]),(index[v],index[u])):
                    assert i!=j and w%1000==0
                    z[i]=add(z[i],mul((w//1000,)*2,add(box[i],neg(box[j]))))
                    jac[i][i]=add(jac[i][i],(w,w))
                    jac[i][j]=add(jac[i][j],(-w,-w))
            diag=[r[i][0]-sum(max(b,-a) for j,(a,b) in enumerate(r) if j!=i)
                  for i,r in enumerate(jac)]
            raw.append((box,z,tuple(t for u in f for t in support(u)),diag))
        grids.append(raw)
    return names,seq,grids

def load_chart(mode,loads):
    ans=[]
    slack=None
    for box,z,f,diag in mode:
        high=[]
        for i,(l,r) in enumerate(loads):
            assert type(l)==type(r)==int
            gap=l*S+diag[i]
            slack=gap if slack is None else min(slack,gap)
            if gap<=0: raise ValueError(f"charge inverse unresolved at {box}, row {i}")
            full=add(z[i],mul((l*S//1000,r*S//1000),add(box[i],(-500,-500))))
            high.extend(support(full))
        ans.append((box,tuple(high),f))
    return ans,slack

def setup(d,cache):
    names,seq,grids=compile_grid(d,cache)
    B=[amount(d['nodes'][k]['budget']) for k in names for _ in range(2)]
    w=d['window']
    assert w>0 and type(w)==int
    leak=[-(-b//w) for b in B]
    initial=[d['nodes'][n]['initial'] for n in names]
    for l,r in initial: assert d['domain'][0]<l<=r<d['domain'][1]
    for loads in product(*(parts(d["nodes"][n]['load']) for n in names)):
        charts,slack=zip(*(load_chart(g,loads) for g in grids))
        starts=[q for box,q,_ in charts[0] if all(l<=b and a<=r for (a,b),(l,r) in zip(box,initial))]
        start=list(map(max,zip(*starts)))
        assert len(start)==len(B)
        yield names,seq,loads,charts,min(slack),start,B,leak
