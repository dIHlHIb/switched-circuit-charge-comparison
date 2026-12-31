"""Search for a shared read and precharge clock. Recheck after cutting."""
from pathlib import Path
import json
from circuit import setup
from replay import verify
if not __debug__: raise RuntimeError("enable assertions")
d=json.loads(Path("cases/nor.json").read_text())
cert=json.loads(Path("results/nor.json").read_text())
cache={tuple(k):list(map(tuple,v)) for k,v in cert["bounds"]}
assert d['step']==1
can_sense=set(range(51))
can_return=set(range(1,101))
for j,(_,modes,loads,charts,_,initial,cap,_) in enumerate(setup(d,cache)):
    for label,(evaluation,restore) in cert["cycles"][j]["scenarios"].items():
        for t in list(can_return):
            if any(u>v for u,v in zip(restore[t],initial)): can_return.discard(t)
        chart=charts[modes[label][0]]
        left,right=d["cases"][label][0]["assert"]["out"]
        for t,(a,b) in enumerate(zip(evaluation,evaluation[1:])):
            for box,q,_ in chart:
                if any(-q[i^1]>max(a[i],b[i])+cap[i]+1 for i in range(2)): continue
                l,r=box[0]
                if l<=left or r>=right:
                    # Closed test touches the interval even at a common knot.
                    can_sense.difference_update(range(t+2))
                    break
t,p=min(can_sense),min(can_return)
print("first integer windows with this table",t,"through 50 ps; precharge",p,"ps")
for ev,pre in d["cases"].values():
    ev["observe"]=[t,50]
    pre["duration"]=p
for cycle in cert["cycles"]:
    for ev,pre in cycle["scenarios"].values(): del pre[p+1:]
verify(d,cert)
Path("cases/fast.json").write_text(json.dumps(d,indent=2)+"\n")
