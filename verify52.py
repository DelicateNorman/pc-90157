"""Exact mean bounds and rational sign tests in 50 and 52 orbitals."""
from pathlib import Path
import json
from verifycross import cases,verify
from mean52 import check,PARAM

def run(m):
    data=json.loads(Path(__file__).with_name(f'cross{2*m}.json').read_text())
    ks_list=[k for k in cases(m) if k!=(8,9,9)]
    assert set(data)=={'-'.join(map(str,k)) for k in ks_list}
    stats=[]
    for ks in ks_list:
        raw,cert=data['-'.join(map(str,ks))]
        total,coeff,values,_=verify(ks,raw,cert)
        if ks in PARAM:print(ks,*check(ks,*raw[:4]),flush=True)
        stats.append((len(cert),len(coeff),len(values),-total))
    a,b,c,d=zip(*stats)
    print(m,len(stats),sum(a),sum(b),sum(c),min(d)//10**15,flush=True)


if __name__=='__main__':
    for m in (25,26):run(m)
