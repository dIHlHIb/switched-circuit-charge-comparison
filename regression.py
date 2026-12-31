"""Checks designed to reject broken output and compare distinct calculations."""
import copy,json,runpy
from fractions import Fraction as F
from pathlib import Path
from replay import verify
from column import check
from kernels import bound
from synth import solve
if not __debug__: raise RuntimeError("enable assertions")

def column_reference():
    def exactzip(*args,strict=False):
        if strict: assert len(set(map(len,args)))==1
        return zip(*args)
    src=runpy.run_path("sources/sram-voltage-temperature-read-window/verify.py",
                       init_globals=dict(zip=exactzip))
    # Same published hypotheses. The independent program uses a rounded
    # capacitance envelope, the reference keeps the tighter sums.
    keys='c signal C load comp burst idleDraw idleBack recDraw idleCost recCost reverse H Q HQ plateau signalPay loadPay'
    vals='.76 .34 .93 1.10 .00069 .0012 .0015 0 .05 .00005 .01 .0005 .0001 .55 .16 .23 1.10 1.50'
    caps=dict(exactzip(keys.split(),map(F,vals.split())))
    src["limits"](caps)
    n=0
    for obj in json.loads(Path("results/clocks.json").read_text()):
        c,w=obj["cap"],F(obj["w"])
        for k in range(1,c*4//5+1):
            for t,p in [(150,50),(obj["observe"],obj["precharge"])]:
                v=src["slacks"](caps,k,c,w,t,p)
                lower=check(c,k,w,t,p)
                assert len(v)==len(lower)==12
                assert all(x>=y>0 for x,y in zip(v.values(),lower.values()))
                n+=12
    print(n,"exact clock margins confirmed by public reference")

def damage():
    case=json.loads(Path("cases/nor.json").read_text())
    cert=json.loads(Path("results/nor.json").read_text())
    for kind in ("drift","reset","claim","cycle return","upper landing"):
        d=copy.deepcopy(case)
        c=copy.deepcopy(cert)
        trajectory=c["cycles"][0]["scenarios"]["00"]
        if kind=="drift": trajectory[0][1][0]-=1
        if kind=="reset": trajectory[1][0][1]-=1
        if kind=="claim": d["cases"]["00"][0]["assert"]["out"][0]=980
        if kind=="cycle return": trajectory[1][-1][0]+=1000000000
        if kind=="upper landing": trajectory[0][0][0]+=10000000000
        try: verify(d,c)
        except AssertionError as ex:
            assert ex.args[0][0]==kind,ex
            print("rejected",kind)
        else: raise AssertionError(("false acceptance",kind))

def linked():
    # An analytically soluble two-node check with a mutual capacitor, no current
    # and a balanced initial charge. Any motion is forbidden by the equations.
    d={"nodes":{k:dict(load=[3,3],initial=[v,v],budget=0)
                for k,v in [("x",700),("y",300)]},
       "devices":[],"supply":1000,"idle":{},"spacing":25,"domain":[0,1000],
       "caps":[["x","y",1]],"window":10,"step":1,
       "cases":{"kept":[dict(jump={},duration=2,pins="idle",observe=[0,2],
                             **{"assert":{"x":[500,900],"y":[100,500]}})]}}
    levels=solve(d,{})
    verify(d,json.loads(json.dumps(dict(bounds=[],cycles=levels))))

def kernel_sanity():
    # Enumerate separated supports on a finite integer-age grid with unit
    # masses, using discrete dynamic programming independently of alignment.
    import math
    for x,y in [(1,2),(2,1),(1,1)]:
        for a,b in [(15,320),(320,15),(108,108),(50,35),(35,50)]:
            dp=[0.]*10
            for t in range(1201):
                val=x*math.exp(-b*t/1000)-y*math.exp(-a*t/1000)
                dp.append(max(dp[-1],dp[-10]+val))
            h=float(bound(x,y,a,b))
            assert dp[-1]<=h+1e-10 and dp[-1]>=h-.05
    print("15 discrete support stress tests passed (floating diagnostic)")

if __name__=="__main__":
    column_reference()
    damage()
    linked()
    kernel_sanity()
