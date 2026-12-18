"""Exact univariate certificate. SymPy 1.14.0; run with assertions enabled."""
from functools import cache
from math import comb, factorial
from pathlib import Path
import json
from sympy.polys.fields import field
from sympy import QQ

K,u=field('u',QQ)
from math import comb,prod
from fractions import Fraction as Q
def parameters(m):
    k=[3,6,m-9]
    s,e0,e1,c0,c1={28:(835,862,750,3550,5420),29:(842,868,760,3570,5480)}[m]
    sig=Q(s,1000)
    assert Q(1,2)<sig<1 and sig**2-sig+2*prod(Q(i,m-i) for i in k)>0
    p=[Q(comb(i,2),comb(m-i,2)) for i in k]
    assert sig**2>p[0]*p[1] and sig**3-sig*sum(p[i]*p[i-1] for i in range(3))-2*prod(p)>0
    y=3*sig/(2-sig)
    for i,e,c in ((0,e0,c0),(1,e1,c1)):
        h=k[i]
        d=Q(c,1000)
        eta=Q(e,1000)
        g,j=[k[t] for t in range(3) if t!=i]
        v=(y-eta)**2
        assert y>eta>0 and 4*eta>v and (4*eta-v)**2>Q(g*j,(m-g)*(m-j))*(4-v)**2
        D=Q((h+1)*(m-h),m)
        assert 1<d<D
        L=m*(D-1+eta**2)/d
        J=h*(1-d/(h+1))
        assert 4*(h+1)**2*J<=h*h*L and L*J<h*h
    return [Q(c0,1000),Q(c1,1000),Q((m-8)*9,m)]


def C(a,b):
    p=K(1)
    for i in range(b):
        p*=a-i
    return p/factorial(b)


class Row(dict):
    def __add__(self,y):
        if y==0:
            return self
        z=Row(self)
        for k,a in y.items():
            z[k]=z.get(k,0)+a
        return z
    __radd__=__add__

    def __mul__(self,c):
        return Row((k,c*v) for k,v in self.items())
    __rmul__=__mul__

    def __sub__(self,y):
        return self+y*(-1)

    def __truediv__(self,c):
        return self*(K(1)/c)


one=Row({():K(1)})


def system(dim=None):
    m=30+u if dim is None else dim
    N=2*m
    r,k=3,6
    if dim is not None:
        bounds=parameters(m)
    j=(r,k,m-r-k)
    b=[2*t for t in j]

    def T(s,t,h):
        s,t=sorted((s,t))
        if s==t and s!=2:
            h=min(h,b[s]-h)
        return Row({(s,t,h):K(1)}) if h else one

    @cache
    def S(s,t,h):
        return sum(T(s,t,i)*((-1)**i*C(b[t]-i,h)) for i in range(b[min(s,t)]+1))

    @cache
    def w(s,t,h):
        a,d=b[s],b[t]
        return (S(s,t,h)-sum(w(s,t,i)*(C(d-i,h-i)*C(a+d-h-i,a-i))
                              for i in range(h)))/C(a+d-2*h,a-h)

    @cache
    def Q(s,t,h):
        return T(s,t,h)-sum(Q(s,t,i)*(comb(i,h)**2/C(N-b[s]-b[t]+2*i,i-h))
                            for i in range(h+1,b[s]+1))

    @cache
    def M(s,t,h):
        return T(s,t,h)-sum(M(s,t,i)*(C(b[s]-i,h-i)*C(b[t]-i,h-i)/C(N-2*i,h-i))
                            for i in range(h))

    def J(s,t,h):
        gain=[C(v,h//2)*C(m-v,h//2) for v in j]
        x,y=gain[s]/gain[0],gain[t]/gain[0]
        return M(s,t,h)-M(0,t,h)*x-M(s,0,h)*y+M(0,0,h)*(x*y)

    F=S(0,1,0)
    f=comb(r+k,r)*C(m-k,r)/C(m,r)
    E=[sum(T(s,t,1) for t in range(3))-one*b[s] for s in range(3)]
    E.extend([S(0,2,0)-F,S(1,2,0)-F])

    @cache
    def H(a,h):
        s,t=[v for v in range(3) if v!=a]
        p=m-j[a]
        cap=C(p,h//2)*C(j[a]+h//2,h//2)/C(m,h//2)
        if dim is not None and h==2:
            cap=K(bounds[a].numerator)/bounds[a].denominator
        d=C(2*p,h)
        v=[C(b[s],h),C(b[t],h)]
        X=sum(T(s,t,i)*((-1)**i*comb(i,h)) for i in range(h,b[s]+1))
        G=[[S(t,s,h),X],[X,S(s,t,h)]]
        B=[[G[i][l]/f-(F-one*f)*(v[i]*v[l]/(d*f)) for l in range(2)]
           for i in range(2)]
        B=[row+[one*vi] for row,vi in zip(B,v)]+[[one*vi for vi in v+[d]]]

        def hole(y,q):
            return sum(T(y,a,i)*((-1)**i*C(b[y]-i,q-i)) for i in range(q+1))
        z=sum(hole(a,i)*((-1)**i*C(2*p-i,h-i)) for i in range(h+1))
        P=[[T(s,s,h),T(s,t,h),hole(s,h)],[T(t,s,h),T(t,t,h),hole(t,h)],
           [hole(s,h),hole(t,h),z]]
        return [[B[i][l]-P[i][l]/cap for l in range(3)] for i in range(3)]

    def G(a,i=0,l=0):
        D=H(a,2)
        c=[C(j[t],2)/C(m-j[a],2) for t in range(3) if t!=a]
        return D[i][l]-D[2][l]*c[i]-D[i][2]*c[l]+D[2][2]*(c[i]*c[l])

    def L(a):
        s,t=[j[v] for v in range(3) if v!=a]
        v=[K(1),-C(s,3)*t/(s*C(t,3)),C(s,3)*(t-s)/(s*C(s+t,3))]
        D=H(a,4)
        return sum(D[i][l]*(v[i]*v[l]) for i in range(3) for l in range(3))

    rows=E+[F-one*f]
    if dim is not None:
        rows.append(one)
    for s,t in [(0,1),(0,2),(1,2)]:
        for i in range(1,b[s],2):
            rows.extend([w(s,t,i),Q(s,t,i)])
    if dim is None:
        rows.extend(L(a) for a in range(3))
    sizes=[1]*(len(rows)-5)

    def block(n,g):
        sizes.append(n)
        rows.extend(g(i,l)*(2 if i!=l else 1) for i in range(n) for l in range(i+1))
    block(2,lambda i,l:M(i,l,1))
    if dim is not None:
        for h in (2,3,4):
            block(3,lambda i,l:M(i,l,h))
        for a in range(3):
            block(2,lambda i,l:G(a,i,l))
            block(3,lambda i,l:H(a,4)[i][l])
        return rows,5,sizes
    block(2,lambda i,l:J(i+1,l+1,2))
    for a in range(3):
        block(2,lambda i,l:G(a,i,l))
    block(3,lambda i,l:M(i,l,3))
    block(2,lambda i,l:J(i+1,l+1,4))
    return rows,5,sizes


def signs(data,first,sizes):
    from sympy.polys.rings import ring
    R,v=ring('v',QQ)
    def check(p):
        assert p.get((0,),0)>0 and min(p.values())>0
        return len(p)
    count=0
    for n in sizes:
        c=n*(n+1)//2
        q=[R.from_dict({(i,):b for i,b in enumerate(row)}) for row in data[first:first+c]]
        first+=c
        count+=check((30+v)**3*q[0])
        if n>1:
            x,y,z=q[:3]
            count+=check(x*z-y*y)
        if n==3:
            a,b,d=q[3:]
            count+=check(d*(x*z-y*y)+2*y*a*b-x*b*b-z*a*a)
    assert first==len(data)
    return count


def verify(key,data):
    rows,start,blocks=system(None if key=='36' else int(key))
    if key!='36':
        assert len(data)==79 and all(type(v) is int for v in data)
        data=[[v] for v in data]
    assert len(rows)==len(data)
    assert all(len(d)>0 and d[-1] and all(type(t) is int for t in d) for d in data)
    count=signs(data,start,blocks)
    D=K.ring.one
    for row in rows:
        for c in row.values():
            D=D.lcm(c.denom)
    D=D.monic()
    assert D.get((0,),0)>0 and min(D.values())>0
    result={}
    deg=-1
    for cs,row in zip(data,rows):
        y=K.ring.from_dict({(i,):c for i,c in enumerate(cs)})
        for key0,c in row.items():
            v=c.numer*D.exquo(c.denom)
            deg=max(deg,v.degree())
            result[key0]=result.get(key0,K.ring.zero)+y*v
    assert not any(result.values())
    print(key,'rows',len(rows),'coordinates',len(result),'D',D.degree(),'row',deg,
          'multiplier',max(map(len,data))-1,'minors',count,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=json.loads(Path(__file__).with_name('tail36.json').read_text())
    data.update(json.loads(Path(__file__).with_name('fin36.json').read_text()))
    for key in ('36','28','29'):
        verify(key,data[key])
