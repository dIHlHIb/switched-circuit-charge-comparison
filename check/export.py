"""Write the certificates as plain numbers for the independent simulators."""
import json, os
R='results/'; B='build/'
d=json.load(open(R+'nor.json'))
with open(B+'table.txt','w') as f:
    for k,v in d['bounds']: print(*k,*[x for p in v for x in p],file=f)
for n in ('fast','nor'):
    c=json.load(open(R+n+'.json'))
    with open(B+f'levels_{n}.txt','w') as o:
        print(len(c['cycles']),file=o)
        for cy in c['cycles']:
            print(*cy['load'][0],file=o)
            for l in ('00','01','10','11'):
                for ph in cy['scenarios'][l]:
                    print(len(ph),file=o)
                    for a in ph: print(*a,file=o)
for n in ('domino','latch'):
    if not os.path.exists(R+n+'.json'): continue
    d=json.load(open(f'cases/{n}.json')); c=json.load(open(R+n+'.json'))['cycles'][0]
    names=list(d['nodes']); N=d['nodes']
    with open(B+f'two_{n}.txt','w') as o:
        print(*[N[k]['load'][0] for k in names],*N[names[0]]['initial'],*N[names[1]]['initial'],len(d['cases']),file=o)
        for l,phases in d['cases'].items():
            print(len(phases),file=o)
            for p,lev in zip(phases,c['scenarios'][l]):
                pin=d['idle'] if p['pins']=='idle' else p['pins']
                a=[p.get('assert',{}).get(k,[-999,9999]) for k in names]
                print(p['duration'],*p.get('observe',[1,0]),*a[0],*a[1],*pin.get('pre',[0,0]),*pin.get('a',[0,0]),
                      float(p['jump'].get(names[0],0)),len(lev),file=o)
                for r in lev: print(*r,file=o)
