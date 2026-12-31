"""Compare matrix entries to the prior polarization calculation."""
from unittest.mock import patch
import checks,fastforms as f
from checks import R,replayinner30 as ref
def run():
    passed=0
    for batch in (38,42):
        for i,(data,x,tree,lp,w,rec) in enumerate(checks.prepare(batch)):
            row=next(r for r in tree if isinstance(r,list))
            K=tuple(data[0])
            for level in range(1,16):
                point=[R(3,7),R(11,31),R(137,1001)] if level==1 else []
                candidate=f.matrix(point,row,level,K)
                def compare(M):
                    assert M==candidate
                with patch.object(ref,'quadratic',compare):
                    ref.test_form(point,row,level,K)
                passed+=1
    for i in range(6):
        M=[[int(i!=k and k==j) for j in range(6)] for k in range(6)]
        try:f.positive(M)
        except AssertionError:continue
        raise AssertionError('zero pivot accepted')
    print(passed,'entrywise matrix comparisons, 6 singular controls')
if __name__=='__main__':run()
