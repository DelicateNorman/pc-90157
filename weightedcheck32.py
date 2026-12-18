from itertools import combinations,product
from math import factorial

class G:
    __slots__='real','imag'
    def __init__(self,x,y=0):
        self.real,self.imag=x,y
    def __eq__(self,x):return self.real==x.real and self.imag==x.imag
    def __add__(self,x):return G(self.real+x.real,self.imag+x.imag)
    __radd__=__add__
    def __neg__(self):return G(-self.real,-self.imag)
    def __sub__(self,x):return self+(-x)
    def __rsub__(self,x):return -self+x
    def __mul__(self,x):
        return G(self.real*x.real-self.imag*x.imag,self.real*x.imag+self.imag*x.real)
    __rmul__=__mul__
    def conjugate(self):return G(self.real,-self.imag)
    def __pow__(self,n):
        p=G(1)
        for _ in range(n):p=p*self
        return p

def check():
    # Integer real and imaginary parts. Weights 1, 4/9, 1/9 after a common rescaling.
    def ip(a,b):return sum(x.conjugate()*b.get(k,0) for k,x in a.items())
    def norm(a):return ip(a,a).real
    def term(out,k,x):out[k]=out.get(k,0)+x
    def sign(i,j):return (-1)**sum(a>b for a in i for b in j)
    def drop(v,A):
        out={}
        for k,x in A.items():
            for p,y in v.items():
                if p<=k:term(out,k-p,sign(p,k-p)*y.conjugate()*x)
        return out
    def one_body(v):
        for p,z in v.items():
            a,b=sorted(p)
            yield a,b,z
            yield b,a,-z
    def cross(v,w,Y,Z):
        # <Y, Gamma(G_v G_w^*) Z>
        ans=0
        for a,b,x in one_body(v):
            for c,d,y in one_body(w):
                if b==d:
                    ans+=x*y.conjugate()*ip(drop({frozenset([a]):1},Y),drop({frozenset([c]):1},Z))
        return ans
    pairs=[(0,1),(1,2),(2,3),(0,4)]
    modes=[{frozenset(p):u*G(0,1)**(i*k) for k,p in enumerate(pairs)} for i,u in enumerate((3,2,1))]
    assert [norm(v) for v in modes]==[36,16,4]
    assert all(ip(v,w)==0 for v,w in combinations(modes,2))
    def add(v,Y):
        out={}
        for p,x in v.items():
            for k,z in Y.items():
                if not p&k:term(out,p|k,x*z*sign(p,k))
        return out
    for n in (31,32,6):
        if n==6:
            pairs=[(0,1),(1,2),(3,4),(5,6)]
            modes=[{frozenset(p):u*G(0,1)**(i*k) for k,p in enumerate(pairs)} for i,u in enumerate((3,2,1))]
        X={frozenset(range(n+2))-frozenset(j):((G(0,1))**i)*(1+i%5)
           for i,j in enumerate(combinations(range(8),2))}
        prev=[X]
        for depth in (1,2):
            T=C=D=E=wrong=Tnext=norms=0
            curr=[]
            for U in prev:
                Y=[drop(v,U) for v in modes]
                curr.extend(Y)
                H={}
                for v,y in zip(modes,Y):
                    for k,z in add(v,y).items():term(H,k,z)
                t=sum(norm(y) for y in Y)
                assert ip(U,H)==t
                norms+=norm(H)
                T+=t
                C+=sum(norm(v)*norm(y) for v,y in zip(modes,Y))
                Tnext+=sum(norm(drop(v,y)) for v in modes for y in Y)
                D+=sum(cross(v,w,y,z) for v,z in zip(modes,Y) for w,y in zip(modes,Y))
                wrong+=sum(cross(w,v,y,z) for v,z in zip(modes,Y) for w,y in zip(modes,Y))
                E+=sum(cross(v,v,y,y) for v in modes for y in Y)
            assert norms==C+Tnext-D and norms!=36*T+Tnext-D
            assert E.real>0 and D!=wrong
            assert (E+depth*D).real>=0 and E.imag==D.imag==0
            assert T**2<=sum(norm(u) for u in prev)*norms
            print(n,depth,int(T),int(C),int(D.real),int(E.real))
            if n==6:
                # Exact moments through (3,3) by four phases and three radii.
                law=[(0,12)]+[(z*G(0,1)**i,w) for i in range(4) for z,w in ((1,8),(2,1))]
                assert all(sum(w*z**p*z.conjugate()**q for z,w in law)==48*factorial(p)*(p==q)
                           for p,q in product(range(4),repeat=2))
                val=0
                for (x,a),(y,b),(z,c) in product(law,repeat=3):
                    u={p:sum(v[p]*r for v,r in zip(modes,(x,y,z))) for p in modes[0]}
                    V=X
                    for _ in range(depth):V=drop(u,V)
                    val+=a*b*c*cross(u,u,V,V)
                assert val==48**3*factorial(depth)*(E+depth*D)
                assert val.imag==0
            prev=curr

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
