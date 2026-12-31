"""Interpret the coupled race as moving slabs. Velocity enclosures and
post-event x-strips are provided by the interval front end."""
import os,subprocess,hashlib,json
from pathlib import Path
from faces import classify,minimum_end
if not __debug__: raise RuntimeError("enable assertions")
ROOT=Path("sources/voltage-time-comparator-certificate")
U=10**6
S=U**2
def check(positive):
    path="pass.rows" if positive else "fail.rows"
    h=hashlib.sha256()
    count=0
    blocks=[]
    # All upper steps are exact affine barriers over one progress segment.
    args=["good","227900","25","80"] if positive else ["bad","227830","10"]
    with subprocess.Popen(["build/race",*args],stdin=subprocess.PIPE,stdout=subprocess.PIPE,
                          env=dict(os.environ,RACE_OUT="stream")) as proc:
        rows=proc.stdout
        for header in rows:
            h.update(header)
            ident,*rest=header.split()
            assert ident==b"B"
            l,r,g,a,b,limit,n,m,ycut,yend=map(int,rest)
            assert 0<limit<=13930*S//1000 and n>0 and m>0
            if positive:
                assert 683950<=l<r<=930000 and g==min(666050,r-167900)
                assert 9500000<=a<b<=10500000
            else:
                assert (l,r,g,a,b)==(833915,833915,666085,10500000,10500000)
            y=S//100
            x=0
            least=10**18
            prev=(520000,520000)
            energy=[0,0]
            for j in range(n+m):
                line=next(rows)
                h.update(line)
                t,w,rate,dy,x0,x1=map(int,line.split())
                assert 0<rate<10**13 and 0<dy and 0<=x0<x1<=800000
                if j<n:
                    assert (x0,x1,t)==(x,x+w,x) and 0<w<=4000
                    x=x1
                    num,den=rate*w,U
                else:
                    assert prev[0]<=x0<=prev[1]<=x1
                    prev=(x0,x1)
                    assert t==j-n and w==(m if positive else 25000)
                    num,den=rate*2,w
                sign=1 if positive else -1
                # Independently produce the moving face for this measured rate.
                end=minimum_end(sign*y,sign*num,den=den)
                assert end==sign*(y+dy), ("endpoint",count,j)
                # Coordinates before stopping are bounded by one volt in magnitude.
                choice,gap=classify(S,sign*num+den*(sign*y-end))
                assert choice=="flow" and gap<den, ("slope",count,j,gap)
                least=min(least,gap)
                energy[int(j>=n)]+=num
                y+=dy
                if j==n-1: assert x==520000 and ycut==y
                if positive or j<n+m-1: assert y<480000*U
            if positive: assert y==yend<480000*U
            else: assert m==24998 and y>=yend==480000*U
            count+=n+m
            blocks.append([l,r,g,a,b,limit,n,m,ycut,y,least,*energy])
            proc.stdin.write(b"+")
            proc.stdin.flush()
        assert proc.wait()==0
    digest=next(line.split()[0] for line in (ROOT/"evidence.sha256").read_text().splitlines()
                if line.split()[1]==path)
    assert h.hexdigest()==digest
    assert blocks
    if positive:
        x=683950
        z=9500000
        for l,r,g,a,b,*_ in sorted(blocks):
            assert l==x and a==z
            if a==9500000: edge=r
            assert r==edge
            if b==10500000: x,z=r,9500000
            else: z=b
        assert (x,z)==(930000,9500000)
    else: assert len(blocks)==1
    print(path,h.hexdigest(),len(blocks),"blocks",count,"steps",
          "max deadline in 10^-12 ps",max(row[5] for row in blocks),
          "gap pV",480000*U-max(row[9] for row in blocks))
    return blocks
if __name__=="__main__":
    Path("results/race.json").write_text(json.dumps([check(True),check(False)])+"\n")
