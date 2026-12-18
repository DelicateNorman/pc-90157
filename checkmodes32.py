"""Independent occupation test for the leading mode in front32.md."""
from weightedcheck32 import G
from itertools import combinations
from fractions import Fraction as Q
from math import comb


def norm(w):
    return sum(v.real**2+v.imag**2 for v in w.values())


def wedge(g,z,lower):
    # Bit masks with an arbitrary ordering of disjoint canonical pairs.
    out={}
    for p,b in g.items():
        for k,x in z.items():
            if (k&p)!=(p if lower else 0):continue
            i=p.bit_length()-1
            j=(p^(1<<i)).bit_length()-1
            s=(-1)**((k&((1<<i)-(1<<(j+1)))).bit_count())
            out[k^p]=out.get(k^p,0)+s*x*(b.conjugate() if lower else b)
    return out


def mode(g,z):
    assert all(p.bit_count()==2 for p in g)
    assert sum(g).bit_count()==2*len(g)
    assert all(k.bit_count()==32 for k in z)
    mass=norm(z)*norm(g)
    add=norm(wedge(g,z,False))
    remove=norm(wedge(g,z,True))
    cost=[0,0,0]
    for p,b in g.items():
        for k,x in z.items():
            cost[(p&k).bit_count()]+=norm({0:b*x})
    assert sum(cost)==mass>0
    h=cost[1]+2*cost[2]
    assert add-remove==mass-h
    assert add<=17*cost[0]
    assert 15*h<=2*(16*mass-remove)
    if cost[1]:
        assert add-remove!=mass-2*cost[2]
        assert add-remove!=mass-2*(cost[1]+cost[2])
    return 15*h==2*(16*mass-remove),bool(cost[1])

def paired(m):
    # Count coherent additions and removals in the paired input.
    mass=m*comb(m,16)
    add=17**2*comb(m,17)
    remove=(m-15)**2*comb(m,15)
    h=2*m*comb(m-1,15)
    assert add-remove==mass-h
    assert 15*h==2*(16*mass-remove)
    assert 16*h>2*(16*mass-remove)
    for r in range(1,16):
        value=Q(comb(16,r)**2*comb(m,16),comb(m,r)*comb(m,16-r))
        assert value==Q(comb(16,r)*comb(m-16+r,r),comb(m,r))


def check():
    pairs=[(1<<i)|(1<<(11-i)) for i in range(6)]
    full=(1<<32)-1
    part=(1<<36)-1
    count=eq=singles=0
    for seed in range(1,10):
        g={p:G((seed+i)%7-3,(3*i+seed)%9-4) for i,p in enumerate(pairs)}
        inputs=[{full:G(2,-1)},{part^15:G(-1,2)}]
        for width in (7,9,11,12):
            inputs.append({part^sum(1<<i for i in j):G((seed*k)%11-4,(k+seed)%5-2)
                           for k,j in enumerate(combinations(range(width),4))})
        for Z in inputs:
            e,s=mode(g,Z)
            eq+=e
            singles+=s
            count+=1
    assert eq==9 and singles==count-eq
    print("mode tests, saturation, single occupancy",count,eq,singles)
    cases=(3599,3600,3601,4000,10000,39999,40000,40001,10**7)
    for m in cases:paired(m)
    print("paired equality and cut normalizations",len(cases),15*len(cases))


if __name__=='__main__':
    if not __debug__:raise RuntimeError("enable assertions")
    check()
