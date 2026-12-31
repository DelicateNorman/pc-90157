"""Check scalar prices, PSD blocks and all coefficients in two bases."""
from prefix import v,u,J,W,Y,json,Path,Q
import tables
def audit(side,case,data):
    assert side in ('u','v') and case in (0,2,3,4,6)
    tables.params[8]=tables.last if case==6 else tables.base
    X,w,den,I,prices=data
    assert X==Y[0] and W==w and len(prices)==955+(case==6)
    assert I==sorted(set(I)) and len(I)==58 and 0<=I[0]<=I[-1]<len(prices)
    assert all(type(t)is int for t in [den,*I,*prices]) and den>0
    y=[p if j in I else p*den for j,p in enumerate(prices)]
    assert y[6]>0 and y[-1]>0
    if case==6:assert y[122]>0 and y[-23]>0
    d=[Q(*p)for p in w]
    if side=='v':
        rows,sizes=v.raw(8,d,Q(47,6)-Q(555,1000),Q(110 if case==6 else 145,100),case)
        assert len(rows)==len(y),(len(rows),len(y))
        v.pd(y,sizes)
    else:
        rows=[];sizes=[]
        for dim,b in u.alternate(8,d,case):
            u.test_signs(dim,y[len(rows):len(rows)+len(b)])
            if dim:sizes.append(dim)
            rows.extend(b)
    A={}
    for r,c in zip(rows,y,strict=True):
        for k,p in r.items():A[k]=A.get(k,0)+p*c
    bad={k for k in A if A[k]}
    print(side,case,len(A),'pivots',sum(sizes),'nonzero',len(bad),list(bad)[:4],flush=True)
    assert not bad and len(A)==56

    assert sum(sizes)==475+(case==6)
    return y

def run():
    for j in (0,2,3,4,6):
        data=Y if j==6 else json.loads(Path(f'base/cap0_{j}.json').read_text())
        y=audit('v',j,data)
        assert y==audit('u',j,data)
    return y
if __name__=='__main__':run()
