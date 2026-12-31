"""Exact postprocessing of the exported enclosures. Python 3.10+, standard library."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import math

if not __debug__:
    raise SystemExit("Run with assertions enabled")
Q = F
S = F('0.05')
MINIMA = {'signal', 'drift', 'dc', 'inverse', 'start', 'c'}
LABELS = 'source drop sink rise keeper high surplus late early offRate offGuard restart'.split()
def unpack(text):
    fields, levels = {}, []
    for line in text.splitlines():
        key, *raw = line.split()
        numbers = [F(float.fromhex(item)) for item in raw]
        if key == 'levels':
            assert len(numbers) == 32 and min(numbers) >= 0
            levels.append(numbers)
        else:
            assert key not in fields and len(numbers) == 2 and numbers[0] <= numbers[1]
            fields[key] = numbers
    assert len(levels) == 18
    for j in range(1,17):
        assert all(a >= b for a,b in zip(levels[j],levels[j+1]))
    return fields, levels
def reduce_box(text):
    data, levels = unpack(text)
    def lo(key): return data[key][0]
    def hi(key): return data[key][1]
    def width(key): return hi(key)-lo(key)
    def radius(key): return max(-lo(key),hi(key))
    def single(key):
        assert width(key) == 0
        return lo(key)
    result = {k: single(k) for k in ('inverse','start','dc','drift','signal','load','burst')}
    assert min(result.values()) > 0
    for k in ('x','y'):
        assert radius(k) < F('0.340001')
        result[k] = hi(k)
    for j,kind in enumerate('HL'):
        assert hi(kind+'Z') >= levels[0][j]+S and lo(kind+'Z') <= -levels[0][j+2]-S
        for phase in ('idle','rec'):
            key = phase+kind+'V'
            assert lo(key) <= 0 <= hi(key) and radius(key) < F('0.340001')
    a, clip = single('weight')/10000, single('clip')/1000
    assert 0 <= a <= 1 and clip >= -levels[-1][3]
    assert result['burst'] >= a*(S+levels[-1][3]+clip)
    result['comp'] = single('comp')+a*S/10
    for phase in ('idle','rec'):
        keys = [phase+k for k in 'HL']
        result[phase+'Cost'] = 2*max(radius(k+'V')*radius(k+'ds') for k in keys)
        result[phase+'Back'] = -min(lo(k+'I') for k in keys)
        result[phase+'Draw'] = max(radius(k+'I') for k in keys)
    assert result['idleBack'] <= 0
    caps = [p+k+'dd' for p,k in product(('rec','idle'),'HL')]
    result['c'] = min(map(lo,caps))
    result['C'] = max(map(hi,caps))
    result['reverse'] = -min(single(k+'near') for k in 'HL')
    result['H'] = hi('HI')
    result['HQ'] = hi('HP')-lo('HQ')
    result['Q'] = max(width('LQ'),width('HQ'))
    result['plateau'] = max(width('LP'),width('HP'))
    result['signalPay'] = (width('LZ')+S)/2
    result['loadPay'] = result['signalPay'] + F(4,25)*(width('HZ')+S)
    return result
def group(rows):
    return {key:(min if key in MINIMA else max)(row[key] for row in rows.values())
            for key in next(iter(rows.values()))}
def limits(d):
    for name,bound in zip('C load comp burst idleDraw idleBack recDraw idleCost recCost reverse H Q HQ plateau signalPay loadPay'.split(),
                          '.93 1.10 .00069 .0012 .0015 0 .05 .00005 .01 .0005 .0001 .55 .16 .23 1.10 1.50'.split(), strict=True):
        assert d[name] <= F(bound), name
    assert d['c'] >= F('.76') and d['signal'] >= F('.34')
    assert 90+64*F('.76') >= 138 and 110+64*F('.93') <= 170 and 60 > 170*F('.35')
def inverse_exp(z,degree=31):
    assert z > 0
    a = F(1)
    for k in range(degree,0,-1):
        a = 1+z*a/k
    return 1/a
def slacks(d,k,cap,w,sense=150,precharge=50,degree=31):
    assert 1 <= k <= 8 and 0 <= w <= F('.1')
    up = 1+w
    idle = 64-k
    cmin = 90+64*min(d['c'],F('.82'))
    cmax = 110+64*max(d['C'],F('.82'))
    b = F('.10')+idle*d['idleCost']
    r = max(0,d['reverse'])*up*k
    h = up*max(0,d['H'])
    net = (1-w)*d['signal']-F('.0725')-r
    low_charge = b+k*d['plateau']+d['signalPay']
    lam = 60/cmax
    settle = F('.30')*cmax*inverse_exp(lam*(precharge-16),degree)
    settle += 64*(d['idleCost']+up*d['idleDraw']/lam)
    settle += F('.1')/(1-inverse_exp(lam*10,degree))
    return dict(zip(LABELS, [
        cap-F('.01')-idle*up*d['idleDraw']-k*max(h,up*d['load']+F('.0033')),
        F('.14')*cmin-b-k*(d['Q']+d['loadPay']),
        S-r, F('.08')*cmin-b-k*d['Q'],
        S-idle*up*d['comp']-k*h,
        F('.02')*cmin-b-idle*d['burst']-k*d['HQ'],
        net, F('.04')*cmin-low_charge,
        (sense-10)*net-low_charge-F('.16')*cmax,
        F('5.39')-up*(idle*d['idleDraw']+k*d['recDraw']),
        F('.01')*cmin-b-k*d['recCost'],
        F('.003')*cmin-settle], strict=True))
def minimum_text(x):
    from decimal import Decimal, ROUND_FLOOR, localcontext
    with localcontext() as ctx:
        ctx.prec, ctx.rounding = 8, ROUND_FLOOR
        return str(Decimal(x.numerator) / x.denominator)

def table(d):
    limits(d)
    for w in [F(0),F('.1')]:
        for cap in (5,10):
            by_count = []
            for k in range(1,1+4*cap//5):
                r = slacks(d,k,cap,w)
                assert min(r.values()) > 0
                by_count.append(r)
            print(f'w={w} cap={cap} mA    '+'  '.join(
                f'{key}={minimum_text(min(case[key] for case in by_count))}' for key in LABELS))
def audit(root):
    paths = list(root.glob('*.txt'))
    keys = {tuple(map(int,p.stem.split('_'))):p for p in paths}
    assert len(paths) == len(keys) == 170
    # The closed Cartesian product of the exact intervals, including both outer boundaries.
    assert set(keys) == {(t,t+5,v,v+10) for t in range(0,85,5) for v in range(950,1050,10)}
    rows = {p.stem:reduce_box(p.read_text()) for p in paths}
    return rows,group(rows)
