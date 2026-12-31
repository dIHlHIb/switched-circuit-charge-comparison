"""Monotone propagation for the moving-level part of the certificate."""
import argparse, json, sys
from pathlib import Path
from circuit import setup, amount, S
from faces import minimum_end

def step(chart,a,dt,cap,drain,floor):
    # b >= min(max required drift endpoint, level making contact impossible).
    # Retention grows monotonically with b. Iterate from a physical floor.
    n=len(a)
    b=[a[i]+dt*floor[i] for i in range(n)]
    for iteration in range(256):
        high=[max(x,y)+z+1 for x,y,z in zip(a,b,cap)]
        new=b.copy()
        for _,q,f in chart:
            if any(-q[i^1]>high[i] for i in range(n)): continue
            for i in range(n):
                need=minimum_end(a[i],f[i]+drain[i],dt,upper=q[i])
                if need>new[i]: new[i]=need
        if b==new: return b
        b=new
    raise ValueError("step iteration limit")

def solve(d,cache):
    out=[]
    assert d['cases'] and type(d['step'])==int and d['step']>0
    for nodes,seq,loads,charts,margin,start,B,leak in setup(d,cache):
        print(f"load {loads} fF, inverse slack >= {margin/S:.5f} fF",flush=True)
        floors=[[min(row[i] for _,_,row in table)+leak[i] for i in range(len(B))] for table in charts]
        scenarios={}
        for label,phases in d["cases"].items():
            assert phases and seq[label][-1]==0
            track=[]
            a=start.copy()
            for j,p in enumerate(phases):
                a=a.copy()
                assert p["jump"].keys()<=set(nodes)
                for i,name in enumerate(nodes):
                    jump=amount(p["jump"].get(name,0))
                    for k in [2*i,2*i+1]: a[k]+=jump
                mode=seq[label][j]
                chart=charts[mode]
                levels=[a]
                assert type(p["duration"])==int and p["duration"]>0
                for t in range(0,p["duration"],d["step"]):
                    dt=min(d["step"],p["duration"]-t)
                    try:
                        b=step(chart,a,dt,B,leak,floors[mode])
                    except ValueError as err:
                        raise ValueError((loads,label,j,t,a)) from err
                    levels.append(b)
                    a=b
                track.append(levels)
            scenarios[label]=track
        out.append({"load":loads,"scenarios":scenarios})
    return out

def generate(source,prefix):
    from replay import verify
    d=json.loads(Path(source).read_text())
    cache={}
    levels=solve(d,cache)
    cert={"bounds":[[key,v] for key,v in sorted(cache.items())],"cycles":levels}
    path=Path(prefix+".json")
    path.write_text(json.dumps(cert,separators=(',',':'))+"\n")
    verify(d,json.loads(path.read_text()),prefix)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("circuit")
    parser.add_argument("prefix")
    a=parser.parse_args()
    try: generate(a.circuit,a.prefix)
    except Exception as e:
        if getattr(e,"stderr",None): print(e.stderr,file=sys.stderr)
        raise
