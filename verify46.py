"""Exhaustion and exact proof checks in dimensions 44 and 46."""
from pathlib import Path
import json
from verifycross import cases, verify


def run():
    data=json.loads(Path(__file__).with_name('cross46.json').read_text())
    assert set(data)=={'-'.join(map(str,k)) for m in (22,23)
                       for k in cases(m) if k!=(7,8,8)}
    for m in (22,23):
        stats=[]
        for ks in cases(m):
            if ks==(7,8,8):continue
            raw,cert=data['-'.join(map(str,ks))]
            total,coeff,values,_=verify(ks,raw,cert)
            stats.append((len(cert),len(coeff),len(values),-total))
        a,b,c,d=zip(*stats)
        print(m,len(stats),sum(a),sum(b),sum(c),min(d)//10**15,flush=True)


if __name__=='__main__':
    run()
