"""Conditional clock search from the coarse public ceilings only.
This does not assume access to the 170 raw parameter cells."""
from fractions import Fraction as F
from functools import lru_cache
import json
from pathlib import Path
if not __debug__: raise RuntimeError("enable assertions")

@lru_cache(None)
def tail(t):
    x=F(35,100)*t
    assert x>0
    term=z=F(1)
    for i in range(1,32):
        term*=x/i
        z+=term
    return 1/z

def check(cap,k,w,t,p):
    # Coarse slopes 138,170 and decay .35 deliberately lose some margin.
    assert 1<=k<=8 and 0<=w<=F(1,10) and 90+64*F(".76")>=138
    assert 110+64*F(".93")<=170 and 170*F(".35")<=60
    idle=64-k
    U=1+w
    # Currents in mA and endpoint costs in fC.
    selected=U*F("1.10")+F(".0033")
    draw=U*F(".0015")
    reverse=k*U*F(".0005")
    noise=F(".1")+idle*F(".00005")
    loss=noise+k*F(".23")+F("1.10")
    rate=(1-w)*F(".34")-reverse-F(".0725")
    reset=51*tail(p-16)+64*(F(".00005")+draw/F(".35"))+F(".1")/(1-tail(10))
    return dict(source=cap-k*selected-idle*draw-F(".01"),
        fall=138*F(".14")-noise-k*F("2.05"),
        sink=F(".05")-reverse, rise=138*F(".08")-noise-k*F(".55"),
        keeper=F(".05")-U*(idle*F(".00069")+k*F(".0001")),
        high=138*F(".02")-noise-idle*F(".0012")-k*F(".16"),
        slope=rate, after=138*F(".04")-loss, early=(t-10)*rate-loss-170*F(".16"),
        drive=F("5.39")-idle*draw-k*U*F(".05"),
        recovery=138*F(".01")-noise-k*F(".01"), restart=138*F(".003")-reset)

def margins(cap,w,t,p):
    rows=[check(cap,k,w,t,p) for k in range(1,1+cap*4//5)]
    return {name:min(row[name] for row in rows) for name in rows[0]}

def main():
    records=[]
    for cap in (5,10):
        for w in (F(0),F(".1")):
            ok=lambda t,p: min(margins(cap,w,t,p).values())>0
            assert ok(150,50)
            t=next(t for t in range(10,151) if ok(t,50))
            p=next(p for p in range(17,51) if ok(150,p))
            assert ok(t,p) and not ok(t-1,p) and not ok(t,p-1)
            m=margins(cap,w,t,p)
            print("mA",cap,"w",w,"observe",t,"precharge",p,
                  "slack fC",float(m["early"]),float(m["restart"]))
            records.append(dict(cap=cap,w=str(w),observe=t,precharge=p,
                                margins={k:str(v) for k,v in m.items()}))
    Path("results/clocks.json").write_text(json.dumps(records,indent=2)+"\n")
if __name__=="__main__": main()
