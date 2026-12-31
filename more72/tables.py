"""Independent checks of the displayed tables. No optimization."""
from math import comb
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import gzip,json
if not __debug__:raise RuntimeError('Enable assertions')
base=Path(__file__).resolve().parent
cases=[
 ((5,14,17),3249,4,822,[650,404,152],[24390,23896,23065,21731],[]),
 ((6,13,17),174363,124,838,[570,456,143],[24809,24338,23457,22156],[731,[30,131,232,65,73],[100,684,1343],[25,197]]),
 ((7,12,17),323817,155,850,[505,492,136],[25101,24642,23720,22476],[738,[39,118,241,70,98],[147,579,1368],[24,197]]),
 ((5,15,16),18411,22,826,[640,416,150],[24508,24028,23151,21836],[]),
 ((6,14,16),92055,62,844,[560,464,138],[24995,24510,23584,22302],[736,[30,150,202,65,85],[100,806,1142],[24,192]]),
 ((6,15,15),515508,341,846,[550,470,137],[25039,24565,23624,22356],[737,[30,175,175,70,98],[100,954,954],[24,192]])]
odd={13:(24,42),15:(49,72),25:(198,110),27:(228,110),29:(234,110),31:(239,156),33:(335,156),35:(407,156)}
def require_integers(x):
    if type(x) is list:
        for v in x:require_integers(v)
    elif type(x) is dict:
        for key,v in x.items():
            assert key.isdecimal()
            require_integers(v)
    else:assert type(x) is int
def audit(data,i):
    j,num,den,s,thresholds,pre,params=cases[i]
    meta,v,tree,lp,w,records=data
    require_integers([meta,v,[x for x in tree if x is not None],lp,w,records])
    assert tuple(meta[0])==j and meta[1]==thresholds and meta[2]=={str(k):p for k,p in enumerate(pre,1)}
    assert meta[4][:4]==params and bool(meta[4])==bool(params)
    assert len(records)==[1,6,8,1,6,6][i]
    assert s==sum(a*(37-a) for a in j)
    H=F(s,108)-F(thresholds[1],1000)
    assert H>7
    if i==2:
        assert meta[6]==[[7194,153],[7346,139],[0,136]]
        assert [x[:2] for x in meta[7]]==[[7194,33681],[7346,37284]]
        assert meta[8]==[[6348,8439,9151],[5750,8124,9108]]
    else:
        assert meta[6:]==[[[0,thresholds[2]]],[],[]]
    for a,b,c in permutations(j):
        assert F(comb(36-a,b)*comb(36-c,b),comb(36,b))==F(num,den)
    gaps=[]
    if params:
        assert H<F(params[0],100)
        for a,B,M in zip(j,params[1],params[2]):
            n=2*a+1
            h,X=odd[n]
            gap=432*M*M-B*(432*comb(n,3)+h*n*(72-n))
            assert gap>0
            gaps.append(gap)
    return j,F(num,den),gaps
def main():
    for n,(h,X) in odd.items():
        for d in range(0,n,2):
            def trace(q):
                return sum((-1)**a*comb(d,a)**2*comb(n-d,q-a) for a in range(q+1))
            x=d*(d+1)
            assert trace(1)==n-x
            loss=36*(trace(3)-comb(n,3))+6*h*(trace(1)-n)
            assert loss==x*(-x*x+(9*n-10)*x-18*n*(n-2)-12-6*h)<=0
            if x==X:assert loss==0
        assert X in [d*(d+1) for d in range(0,n,2)]
    cuts=set()
    for batch in (38,42):
        with gzip.open(base/f'cuts{batch}.json.gz') as f:rows=json.load(f)
        assert len(rows)==3
        for i,row in enumerate(rows,0 if batch==38 else 3):
            j,value,gaps=audit(row,i)
            print(j,value,gaps)
            cuts.update(permutations(j))
            row[0][1][0]+=1
            try:audit(row,i)
            except AssertionError:pass
            else:raise AssertionError('modified threshold')
    assert len(cuts)==33
    assert all((a,b,36-a-b) in cuts for a in (5,6) for b in range(a,18) if b<=36-a-b<=17)
    print('33 ordered cuts, 8 odd bounds, 6 modified parameters rejected')
if __name__=='__main__':main()
