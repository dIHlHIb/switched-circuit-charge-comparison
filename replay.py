"""Verifier for switched circuits. No proposer import. Reforms every support
bound and checks all retained boxes. Raw device boxes are its trust boundary."""
from pathlib import Path
import json, sys
from circuit import setup, amount, S
from faces import classify
if not __debug__: raise SystemExit("assertions must be enabled")

def verify(d,cert,prefix=None):
    cache={tuple(k):list(map(tuple,v)) for k,v in cert["bounds"]}
    assert len(cache)==len(cert["bounds"])
    for val in cache.values():
        assert len(val)==8 and all(type(x)==type(y)==int and x<=y for x,y in val)
    assert d["cases"] and type(d["step"])==int and d["step"]>0
    count=steps=kept=tests=0
    low,high=d["domain"]
    envelopes={}
    summaries=[]
    obligations=[]
    seen=set()
    for names,modes,loads,charts,margin,entry,cap,r in setup(d,cache):
        assert len(cache)==len(cert["bounds"]), "device coverage incomplete"
        case=cert["cycles"][count]
        count+=1
        assert list(map(tuple,case["load"]))==list(loads)
        assert set(d["cases"])==set(case["scenarios"])
        n=len(cap)
        for label,phases in d["cases"].items():
            track=case["scenarios"][label]
            assert phases and len(phases)==len(track) and modes[label][-1]==0
            end=entry
            records=[]
            duties=[]
            for k,p in enumerate(phases):
                loc=(loads,label,k)
                assert set(p["jump"])<=set(names)
                jump=[amount(p["jump"].get(name,0)) for name in names for _ in range(2)]
                T=p["duration"]
                assert type(T)==int and T>0
                times=list(range(0,T,d["step"]))+[T]
                levels=track[k]
                assert len(times)==len(levels)
                assert all(len(row)==n and all(type(x)==int for x in row) for row in levels)
                assert all(x+j<=y for x,y,j in zip(end,levels[0],jump)), ("reset",loc,end,levels[0])
                for x,jump_i,y in zip(end,jump,levels[0]):
                    duties.append(["reset",x,jump_i,y])
                table=charts[modes[label][k]]
                # Existence and uniqueness for every admissible landing charge.
                for box,q,_ in table:
                    for i,(l,h) in enumerate(box):
                        if l==low: assert -q[2*i]>levels[0][2*i+1]+cap[2*i+1], ("lower landing",loc,i,box)
                        if h==high: assert -q[2*i+1]>levels[0][2*i]+cap[2*i], ("upper landing",loc,i,box)
                if "assert" in p or "observe" in p:
                    first,last=p["observe"]
                    assert 0<=first<=last<=T and p["assert"] and set(p["assert"])<=set(names)
                for a,b,t,u in zip(levels,levels[1:],times,times[1:]):
                    steps+=1
                    check="observe" in p and t<=last and u>=first
                    ceil=[max(x,y)+z+1 for x,y,z in zip(a,b,cap)]
                    bottom=[min(x,y) for x,y in zip(a,b)]
                    worst=[None]*n
                    top=[None]*n
                    span=[[high,low] for _ in names]
                    for box,q,f in table:
                        tests+=1
                        # Signed pair is (+z,-z). Lower support is minus opposite upper.
                        if any(q[i^1]+ceil[i]<0 for i in range(n)): continue
                        kept+=1
                        for i,(l,h) in enumerate(box):
                            assert low<l and h<high, ("border",loc,t,box)
                            span[i][0]=min(span[i][0],l)
                            span[i][1]=max(span[i][1],h)
                            if check and names[i] in p["assert"]:
                                x,y=p["assert"][names[i]]
                                assert x<l and h<y, ("claim",loc,t,names[i],box)
                        for i in range(n):
                            if top[i] is None or q[i]>top[i]: top[i]=q[i]
                            need=(u-t)*(f[i]+r[i])
                            choice,_=classify(q[i]-bottom[i],a[i]+need-b[i])
                            if choice!="below":
                                assert choice=="flow", ("drift",loc,t,i,box,need,b[i]-a[i])
                                if worst[i] is None or need>worst[i]: worst[i]=need
                    for i,(l,h) in enumerate(span):
                        assert l<=h, ("empty",loc,t)
                        if check:
                            key=(label,k,names[i])
                            pair=envelopes.setdefault(key,[high,low])
                            pair[:]=min(l,pair[0]),max(h,pair[1])
                    records.append([a,b,worst])
                    for i in range(n):
                        if worst[i] is None: duties.append(["below",top[i],1,bottom[i]])
                        else: duties.append(["flow",a[i],worst[i],b[i]])
                end=levels[-1]
            assert all(x<=y for x,y in zip(end,entry)), ("cycle return",loads,label,end,entry)
            for u,v in zip(end,entry): duties.append(["return",u,0,v])
            obligations.append(duties)
            key=json.dumps(records)
            if key not in seen:
                seen.add(key)
                summaries.append(records)
    assert count==len(cert["cycles"])>0
    print(f"Replay OK. {steps} steps, {tests} boxes, {kept} retained")
    for k,v in sorted(envelopes.items()): print(*k,v,"mV")
    if prefix: Path(prefix+".duties").write_text(json.dumps(obligations,separators=(",",":"))+"\n")
    if prefix: Path(prefix+".steps").write_text(json.dumps(summaries,separators=(',',':'))+"\n")
    return steps,envelopes

if __name__=="__main__":
    case = json.loads(Path(sys.argv[1]).read_text())
    _, envelopes = verify(case, json.loads(Path(sys.argv[2]).read_text()),
                          prefix=sys.argv[3] if len(sys.argv)>3 else None)
    if Path(sys.argv[1]).name == "fast.json":
        targets = {"00": (935,1150), "01": (-50,265), "10": (-50,265), "11": (-50,60)}
        assert targets.keys() == case["cases"].keys()
        for label,(lo,hi) in targets.items():
            phase = case["cases"][label][0]
            assert phase["observe"] == [16,50] and phase["duration"] == 50
            a,b = envelopes[label,0,"out"]
            assert lo <= a <= b <= hi, ("evaluation envelope",label,a,b)
