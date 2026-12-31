"""Check the (9,9,18) prefix data against both previous programs. Uses direct and transfer coordinates."""
from pathlib import Path
from gmpy2 import mpq as Q
import json,sys
sys.path.append(str(Path(__file__).resolve().parent.parent))
if not __debug__:raise RuntimeError('enable assertions')
import direct as v, transfer as u
J=(9,9,18)
P=Q(504,1000)
tau=Q(13,14)
H=Q(7276,1000)
eta=(654,654,501)
sm=(502,502,501)
X=[666666668]+[x*10**6 for x in eta]
Y=json.loads(Path('trialend.json').read_text())
W=Y[1]
assert len(W)==6 and all(len(p)==2 and all(type(k)is int and k>0 for k in p) for p in W)
assert all(Q(*w)<=Q(k,1000) for w,k in zip(W[3:],(6819,6819,9153),strict=True))
assert Y[0]==[X[0]]+[x*10**6 for x in sm]
def overlap():
    # First justify the weaker caps. The bound on the sum then applies to
    # two equal entries in every common frame, giving the stronger caps.
    rough=[(15,2)]*2+[(19,2),(7,1),(7,1),(19,2)]
    v.parameters(*J,X,rough);u.validate(8,36,X,rough)
    tree=json.loads(Path('tree8-504.json').read_text())
    import verifyinner30,replayinner30
    verifyinner30.Q=replayinner30.Q=lambda x,y=1:Q(x)/y
    assert v.boxes(tree,J,eta,P)==u.treecheck(tree,J,eta,P)==(29,292)
    print('overlap',29,292)
    assert P<2*Q(502,1000)**2 and eta[2]==sm[2]
    for q,e,w in zip(J+tuple(36-k for k in J),sm*2,W,strict=True):
        v.cap(36,q,Q(e,1000),Q(*w))
    u.validate(8,36,Y[0],W)
    print('caps',[float(Q(*w))for w in W])
def check(side):
    data=json.loads(Path('deep8/p8.json').read_text())
    for d in range(1,5):data[d]=json.loads(Path(f'deep8/p8d{d}.json').read_text())
    assert len(data)==20
    memo={}
    for l in [H,Q(13,2)]:
        # At the second lower threshold only the fourth moment is used.
        if side=='v':out=v.head(J,[Q(x,1000)for x in sm],P,l,tau,data,memo)
        else:out=u.active(J,Y[0],l,P,data,memo)
        print(side,l,out[0],[s[:3] for s in out[1]],float(l-out[2]),float(out[3]),flush=True)
        assert out[0]==6152 and [s[0] for s in out[1]]==[44,33,30,9]
        assert l==Q(13,2) or out[2]>0
        assert out[3]<Q(1578,1000)

def run():
    overlap()
    for side in ('v','u'):check(side)
if __name__=='__main__':run()
