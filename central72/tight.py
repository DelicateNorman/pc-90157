"""Joint particle/hole and diagonal fluctuation estimate at the symmetric cut."""
import edge_proof as b
from fractions import Fraction as Q

def edge(x,S):
    assert x>=1 and b.H+2*x-1>8
    T=b.H+x
    G=b.G
    assert (T-Q(2,9))/4>1
    # 2/135 from weighted least squares for the two slot errors.
    j=Q(2,3*2)*(Q(1,18)+Q(2,36))
    k=Q(2,3*2)*(Q(1,54)+Q(2,36))
    assert 1/j+1/k==Q(135,2)
    d=Q(135,2)+2+9*S
    gap=(T-Q(2,9))**2/8-2*(3*G(T/2)+G(x))/9+((3*T-2)/4+Q(1,3))**2/d-T-Q(2,9)
    assert gap>0
    return gap

def test():
    for x,S,c in [(Q('1.15'),Q(9,2),Q('1.87')),(Q(1),Q(1,4),Q('1.82'))]:
        b.x=x
        v=edge(x,S)
        m=min(b.cost(Q(11),c))
        print(x,S,c,'gap',v,float(v),'least Bernstein coefficient',float(m))
        for f in [lambda:edge(x,S+1),lambda:b.cost(Q(10),c),lambda:b.cost(Q(11),c-Q('.01'))]:
            try:f()
            except AssertionError:continue
            raise AssertionError('bad control passed')
    print('6 controls rejected')

if __name__=='__main__':
    assert __debug__
    test()
