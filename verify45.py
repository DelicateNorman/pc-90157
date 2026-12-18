"""Certificate check for half-degrees (4,5,m-9). SymPy 1.14 and exact fractions."""
from fractions import Fraction as R
from functools import cache
from math import comb, factorial, prod
from pathlib import Path
import json
from sympy.polys.fields import field
from sympy import QQ


def hypotheses(m,parameters):
    assert len(parameters)==7 and all(type(t) is int for t in parameters)
    sig,*values=[R(t,10**6) for t in parameters]
    js=[4,5,m-9]
    odds=[R(q,m-q) for q in js]
    p=[R(comb(q,2),comb(m-q,2)) for q in js]
    assert R(1,2)<sig<1 and sig**2-sig+2*prod(odds)>0
    assert sig**2>p[0]*p[1]
    assert sig**3>sig*sum(p[i]*p[i-1] for i in range(3))+2*prod(p)
    y=3*sig/(2-sig)
    for i,q in enumerate(js):
        a=values[i]
        d=values[i+3]
        t=(y-a)**2
        assert 0<a<1 and a<y and 4*a>t and 4>t
        assert (4*a-t)**2>odds[i-1]*odds[i-2]*(4-t)**2
        D=R((q+1)*(m-q),m)
        assert 1<d<D
        L=m*(D-1+a*a)/d
        if i<2:
            J=q*(1-d/(q+1))
            assert 4*(q+1)**2*J<=q*q*L and L*J<q*q
        else:
            J=9*(9-d)/8
            assert 4*J<=L and L*J<81
    return values[3:]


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
        return self*(c**(-1))


def system(m,K,bounds=None):
    one=Row({():K(1)})
    def C(a,b):
        p=K(1)
        for i in range(b):
            p*=a-i
        return p/factorial(b)
    N=2*m
    r,k=4,5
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
        if bounds is not None and h==2:
            cap=bounds[a]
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
    if bounds is not None:
        rows.append(one)
    for s,t in [(0,1),(0,2),(1,2)]:
        for i in range(1,b[s],2):
            rows.extend([w(s,t,i),Q(s,t,i)])
    if bounds is None:
        rows.extend(L(a) for a in range(3))
    sizes=[1]*(len(rows)-5)

    def block(n,g):
        sizes.append(n)
        rows.extend(g(i,l)*(2 if i!=l else 1) for i in range(n) for l in range(i+1))
    block(2,lambda i,l:M(i,l,1))
    if bounds is not None:
        for h in range(2,9):
            block(3 if h<=6 else 2,lambda i,l:M(i,l,h))
        for a in range(3):
            block(2,lambda i,l:G(a,i,l))
            block(1,lambda i,l:L(a))
            block(3 if a==2 else 1,lambda i,l:H(a,6)[i][l])
        return rows,5,sizes
    block(2,lambda i,l:J(i+1,l+1,2))
    for a in range(3):
        block(2,lambda i,l:G(a,i,l))
    block(3,lambda i,l:M(i,l,3))
    block(2,lambda i,l:J(i+1,l+1,4))
    rows.extend([M(1,1,5),J(1,1,6)])
    sizes.extend([1,1])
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
        count+=check(q[0])
        if n>1:
            x,y,z=q[:3]
            count+=check(x*z-y*y)
        if n==3:
            a,b,d=q[3:]
            count+=check(d*(x*z-y*y)+2*y*a*b-x*b*b-z*a*a)
    assert first==len(data)
    return count


def verify(key,data):
    K,u=field('u',QQ)
    rows,start,blocks=system(320+u,K)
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



def finite(m,par,y):
    assert len(y)==92 and all(type(x) is int for x in y)
    caps=hypotheses(m,par)
    rows,i,sizes=system(m,R,caps)
    for n in sizes:
        assert y[i]>0
        if n>=2:
            a,b,d=y[i:i+3]
            assert a*d>b*b
        if n==3:
            x,z,w=y[i+3:i+6]
            assert w*(a*d-b*b)+2*b*x*z>a*z*z+d*x*x
        i+=n*(n+1)//2
    assert i==len(y)
    v=sum(row*z for row,z in zip(rows,y,strict=True))
    assert len(v)==42 and not any(v.values())


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    verify('45',json.loads(Path(__file__).with_name('tail45.json').read_text())['45'])
    with Path(__file__).with_name('fin45.jsonl').open() as f:
        for m,line in zip(range(28,320),f,strict=True):
            j,par,y=json.loads(line)
            assert j==m
            finite(m,par,y)
    print('292 finite certificates; 42 coordinates and 92 multipliers each')
