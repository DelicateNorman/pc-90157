"""Specialize the two previous comparison systems to the new data."""
from pathlib import Path
from math import comb
import json,sys,gzip
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
import cutparams72 as tables
import verifycut72 as v,replaycut72 as u,verifycost72 as direct,replaycost72 as second
import verifyinner30,replayinner30,verifytwelve28
from gmpy2 import mpq as R
if not __debug__:raise RuntimeError('Enable assertions')
v.K=verifytwelve28.K=u.R=direct.F=second.Q=R
v.C=lambda n,r:R(comb(n,r))
v.one[()]=R(1)
verifyinner30.Q=replayinner30.Q=lambda x,y=1:R(x)/y
slow_form=replayinner30.test_form
groups={38:[(5,14,17),(6,13,17),(7,12,17)],42:[(5,15,16),(6,14,16),(6,15,15)]}
def prepare(batch):
    expected=groups[batch]
    with gzip.open(here/f'cuts{batch}.json.gz') as f:rows=json.load(f)
    assert len(rows)==3
    for i,(data,x,t,lp,w,rec) in enumerate(rows,4):
        j,thresholds,pre,eta,params,counts,ranges,floors,ceilings=data
        assert all(type(n) is int for n in j+thresholds+eta+counts+list(pre.values()))
        assert all(type(n) is int for row in ranges+ceilings for n in row)
        assert all(type(n) is int for start,val,vec in floors for n in [start,val,*vec])
        if params:assert all(type(n) is int for seq in [[params[0]],*params[1:]] for n in seq)
        assert tuple(j)==expected[i-4]
        assert all(type(q)is int and q>0 for q in thresholds+eta)
        assert 0<thresholds[0]<1000 and set(pre)==set('1234')
        assert bool(params)==(i>4)
        assert len(floors)==(2 if i==6 and batch==38 else 0)
        assert len(ranges)==1+len(floors)
        assert len(rec)==len(ranges)+5*bool(params)
        assert ranges[-1]==[0,thresholds[2]]
        top=R(sum(a*(37-a) for a in j),108)-R(thresholds[1],1000)
        center=R(sum(comb(a,2) for a in j),3*comb(36,2))
        prev=0
        for k,(a,b) in enumerate(ranges):
            end=R(a,1000) if a else top
            assert prev<end<=top and center<R(b,100)<end
            if k:assert floors[k-1][0]==1000*prev
            prev=end
        assert prev==top
        if params:assert top<R(params[0],100)
        # Index 6 has the sharpened fourth-order option. Only (7,12,17)
        # uses nonzero upper endpoints and fourth-order floors.
        tables.triples[i]=tuple(j)
        tables.thresholds[i]=tuple(thresholds)
        tables.prefix72[i]={int(d):p for d,p in pre.items()}
        tables.eta72[i]=tuple(eta)
        tables.params[i]=params
        tables.counts[i]=tuple(counts)
        tables.ranges[i]=list(map(tuple,ranges))
        tables.floors[i]=floors
        tables.ceilings[i]=ceilings
    return rows
def test(i,group,what):
    data,x,tree,lp,w,records=group
    assert v.nrecords(i)==u.nrecords(i)==len(records)
    print('cut',tables.triples[i],what,flush=True)
    if what=='records':
        for j,record in enumerate(records):
            a=v.verify(i,w,*record,j)
            assert a==u.verify(i,w,*record,j)
            print('record',j,a,flush=True)
    if what=='costs':
        for fn in direct.scalar,second.scalar:
            fn(i,w)
            print(fn.__module__,'ok',flush=True)
    if what=='head':
        replayinner30.test_form=slow_form
        if tables.triples[i] in groups[42]:
            from fastforms import test_form
            replayinner30.test_form=test_form
        a=v.bound(i,x,tree,lp,w)
        print('direct',a[0],a[1][0],float(a[2]),flush=True)
        b=u.bound(i,x,tree,lp,w)
        print('transfer',b[0],b[1][1],float(b[1][0]),flush=True)
        assert a[0]==b[0] and a[1][0]==b[1][1]
if __name__=='__main__':
    for batch in (list(map(int,sys.argv[1:])) or [38,42]):
        rows=prepare(batch)
        for what in ('costs','records','head'):
            for i,g in enumerate(rows,4):test(i,g,what)
