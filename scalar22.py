"""One-variable certificate and rational constants in sharp22.md."""
from fractions import Fraction as Q
from itertools import pairwise, combinations_with_replacement, permutations
from math import comb
from scalar import coef

def diagonal():
    F = Q(245,33)
    C = (9+Q(441,190)-Q(98,20))/7
    assert C==Q(122,133)
    a,b,h,k,e = [Q(i,100000) for i in (3605,252000,16380,32470,23300)]
    U=h/C
    assert a<5*h/22 and min(k-e,k-h/2)>0
    def terms(u,row,eps):
        w=C*u-h
        B=a+b*u+2*u*u+8*w/11-2*eps*e*u
        if row==1:
            return k+w/2,B-w/2,None
        if row==2:
            return k+35*w/43-eps*e,B+(27*u-8)*w/43,1+21*u/32
        assert row==3 and eps==1
        z=Q(171,16)/u-u
        return k+2*w/3-e,B+2*w*z/3,(24+14*z)/17
    counts=[]
    def test(G,n,l,r):
        assert l<r
        v=coef(G,n,Q(l),Q(r))
        assert min(v)>0
        counts.append(len(v))
    delta=Q(3,10000)
    test(lambda u:-terms(u,1,0)[1],2,0,delta)
    def discr(u):
        A,B,_=terms(u,row,0)
        return 4*F*u*u*A-B*B
    for row,cuts in [(1,[delta,(3*delta+U)/4,(delta+U)/2,U]),
                     (2,[U,(U+Q(2,5))/2,Q(2,5)])]:
        for l,r in pairwise(cuts):
            test(discr,4,l,r)
    def signs(u):
        A,B,D=terms(u,row,eps)
        c=u*u if row==3 else 1
        return c*(F*u*u-A*D*D),c*(F*u*u+(A*D-B)*D)
    for row,eps,n,l,r in [(2,0,3,Q(2,5),1),(2,1,3,1,Q(323,125)),
                           (3,1,5,Q(2583,1000),Q(32,11))]:
        for j in range(2):
            test(lambda u:signs(u)[j],n,l,r)
    assert Q(2583,1000)<Q(323,125)
    M=6*F+16-Q(9*32,11)-Q(56**2,1540)+Q(2*28**2,231)
    gap=231*a+28*b-120*k-Q(32,11)*e-M
    assert gap==Q(86183,660000)
    assert Q(28**2,120)>6
    print(344,len(counts),"polynomial tests,",sum(counts),"positive coefficients; gap",gap)

def mixed():
    for b in (4,3):
        if b==4:
            F,cap,l1,l2=Q(63,11),Q(221,33),Q(32,27),Q(35,27)
            alpha,beta,K=Q(3,2),Q(1,4),Q(16,25)
            root,top,A,h,B,div=Q(191,295),Q(77,100),36,35,295,Q(140,297)
            want=Q(9283,138600)
        else:
            F,cap,l1,l2=Q(56,11),Q(680,121),Q(1),Q(4,3)
            alpha,beta,K=Q(1),Q(1,5),Q(1,3)
            root,top,A,h,B,div=Q(43,62),Q(9,10),35,32,62,Q(64,33)
            want=Q(3431,3080)
        y=comb(2*b,2)
        c=comb(2*b+4,2)
        n=comb(2*b-3,2)
        C=y-n
        d=comb(2*b-1,2)-n
        j=comb(2*b-2,2)-n
        k=n-comb(2*b-4,2)
        gamma=1-Q(16,26-2*b)
        assert k/cap>gamma*(2*alpha-j/cap) and 2*alpha>j/F
        assert 2*alpha*F**2+C-j>4*(d-j)>0
        H=(2*alpha-j/F)*(F-1)+2*beta*y-beta**2*c-C/F-n
        q=(2*alpha+(d-j)/F)/3
        cut=(q-2*alpha*beta)/alpha**2
        gap=H-Q(21,2)*K
        assert gap==want and Q(20,11)*root**2<top
        limit=Q((b+1)*(11-b),11)
        # Compare all three coefficients of the quadratic in the branch test.
        assert (A-h)*limit+h*(l1+l2)==div*B*root
        assert 4*A*h*F*Q(20,11)==(div*B*(1+root))**2
        assert h*Q(20,11)*(1+4*(l1+l2))/5==div*B
        print("b",b,"S coefficients",C,-d,j,-k,n,"q, cut, gap",q,cut,gap)

def cuts():
    cases={(a,b,c) for a,b,c in combinations_with_replacement(range(2,8),3)
           if b>2 and a+b+c==11}
    assert len(cases)==4
    for triple in sorted(cases):
        F={Q(comb(a+b,a)*comb(11-b,a),comb(11,a)) for a,b,c in permutations(triple)}
        assert len(F)==1
        print(triple,F.pop(),"cuts (retained, total, trace)",
              sorted({(2*a,2*a+2*b,comb(2*a+2*b,2*a))
                      for a,b,c in permutations(triple) if a<=b}))

if __name__=="__main__":
    diagonal()
    mixed()
    cuts()
