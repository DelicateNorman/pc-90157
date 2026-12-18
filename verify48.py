"""All remaining 48-orbital triples, rational signs and mean bounds."""
from pathlib import Path
import json
from verifycross import cases,verify
from mean48 import check,PBOUND

if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('cross48.json').read_text())
    assert set(data)=={'-'.join(map(str,k)) for k in cases(24)}
    stats=[]
    for ks in cases(24):
        raw,cert=data['-'.join(map(str,ks))]
        total,coeff,values,_=verify(ks,raw,cert)
        if ks in PBOUND:print(ks,*check(ks,*raw[:4]),flush=True)
        stats.append((len(cert),len(coeff),len(values),-total))
    a,b,c,d=zip(*stats)
    print(24,len(stats),sum(a),sum(b),sum(c),min(d)//10**15)
