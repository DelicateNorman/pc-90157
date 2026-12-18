"""Raw polynomial and exact rational verifier for (5,5,m-10). Use assertions."""
from fractions import Fraction as R
from functools import cache
from math import comb, factorial, prod
from pathlib import Path
import json
import gzip
from sympy.polys.fields import field
from sympy import QQ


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
    r,k=5,5
    j=(r,k,m-r-k)
    b=[2*t for t in j]

    def T(s,t,h):
        s,t=sorted((s,t))
        if s==1:s=0
        if t==1:t=0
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

    rows=[E[0],E[2],E[3],F-one*f]
    if bounds is None:
        rows.extend(Q(0,0,i) for i in (1,3,5))
        rows.append(Q(0,2,1))
        for i in (3,5,7):
            rows.extend([w(0,2,i)*C(N,10-i),Q(0,2,i)])
        rows.extend([Q(0,2,9),L(0),J(2,2,2),G(0),J(2,2,4),M(2,2,3)])
        return rows,3,[1]*17

    limits,ulim=bounds[:3],bounds[3:]
    rows.append(one)
    for i in range(1,10,2):rows.extend([Q(0,0,i),w(0,2,i),Q(0,2,i)])
    sizes=[1]*(len(rows)-3)
    def block(n,g):
        sizes.append(n)
        rows.extend(g(i,l)*(2 if i!=l else 1) for i in range(n) for l in range(i+1))
    block(1,lambda i,l:M(0,0,1))
    for h in (2,3,4):block(2,lambda i,l:M(2*i,2*l,h))
    block(2,lambda i,l:G(0,i,l))
    block(1,lambda i,l:L(0))
    block(1,lambda i,l:G(2))
    @cache
    def gram(i,l):
        i,l=sorted((i,l))
        if i==0:
            if l==0:return one*C(N,2)
            if l<=3:return one*C(b[l-1],2)
            return one*(N-1)*b[l-4]/K(2)
        if l<=3:return T(i-1,l-1,2)
        if i<=3:return T(i-1,l-4,1)*(b[i-1]-1)/K(2)
        return (T(i-4,l-4,1)*(N-2)+one*b[i-4]*b[l-4])/K(4)
    @cache
    def L3(i,l,t):
        i,l,t=sorted((i,l,t))
        return gram(l,t) if i==0 else Row({(3,i,l,t):K(1)})
    def Z(a,i,l):
        return L3(i,l,a+4) if a<2 else gram(i,l)-L3(i,l,4)*2
    def D(a,i,l):return gram(i,l)+L3(i,l,a+1)-2*Z(a,i,l)
    for a in (0,2):
        s,t=[h for h in range(3) if h!=a]
        q=j[a]
        def inv(i,l):
            if i<2:
                if i==l:
                    u=(s,t)[i];w=(t,s)[i]
                    g=S(w,u,2)
                else:g=sum(T(s,t,h)*((-1)**h*comb(h,2)) for h in range(2,b[s]+1))
                ft=f
                return g/ft-(F-one*ft)*(C(b[(s,t)[i]],2)*C(b[(s,t)[l]],2)/C(N-b[a],2)/ft)
            if l<2:return gram(i-2,1 if (s,t)[l]<2 else 3)
            return D(a,i-2,l-2)
        span=[0,1,3,4]
        ids=([0,1] if a==0 else [0])+[x+2 for x in span]
        block(len(ids),lambda i,l:inv(ids[i],ids[l]))
        def quad(fn):block(4,lambda i,l:fn(span[i],span[l]))
        quad(lambda i,l:L3(i,l,a+1))
        quad(lambda i,l:gram(i,l)*limits[a]-D(a,i,l))
        quad(lambda i,l:gram(i,l)*ulim[a]-L3(i,l,a+1))
        quad(lambda i,l:Z(a,i,l)*(m+1-q)-L3(i,l,a+1))
        quad(lambda i,l:(gram(i,l)-Z(a,i,l))*(q+1)-D(a,i,l))
        if a==2:
            c=5;u0=4
            ratio=C(u0+c,u0)*C(m-c,u0)/C(m,u0)/f
            quad(lambda i,l:D(a,i,l)*ratio-L3(i,l,1))
    return rows,3,sizes

def cap(m,q,eta,d):
    n=m-q
    D=R((q+1)*n,m)
    assert 1<d<=D
    if d==D:return 0
    Z=m*(D-1+eta**2)
    L=Z/d
    if 4*(q+1)*d*(d-1)>=q*Z:return 1
    J=q*(1-d/(q+1))
    if 4*(q+1)**2*J<=q*q*L and L*J<q*q:return 2
    J=n*(n-d)/(n-1)
    assert n>1 and 4*J<=L and L*J<n*n
    return 3


def parameters(m,v,w):
    assert len(v)==3 and all(type(z) is int for z in v)
    s,a,b=[R(i,10**6) for i in v]
    j=(5,5,m-10)
    o=[R(q,m-q) for q in j]
    p=[R(comb(q,2),comb(m-q,2)) for q in j]
    assert R(1,2)<s<1 and s*s-s+2*prod(o)>0
    assert s*s>p[0]*p[1] and s**3>s*sum(p[i]*p[i-1] for i in range(3))+2*prod(p)
    y=3*s/(2-s)
    for i,z in enumerate((a,a,b)):
        t=(y-z)**2
        assert 0<z<min(1,y) and t<4*z and (4*z-t)**2>o[i-1]*o[i-2]*(4-t)**2
    assert len(w)==4 and all(type(z) is int and z>0 for pair in w for z in pair)
    d=[R(*pair) for pair in w]
    tests=[cap(m,q,e,z) for q,e,z in zip((5,m-10,m-5,10),(a,b,a,b),d)]
    return [d[0],d[0],d[1],d[2],d[2],d[3]],tests


def pd(y,sizes):
    i=3
    for n in sizes:
        if n==1:assert y[i]>0
        else:
            a=[[y[i+max(j,k)*(max(j,k)+1)//2+min(j,k)] for k in range(n)] for j in range(n)]
            s=1
            for k in range(n):
                assert a[k][k]>0
                for p in range(k+1,n):
                    for q in range(k+1,n):
                        a[p][q],rem=divmod(a[p][q]*a[k][k]-a[p][k]*a[k][q],s)
                        assert rem==0
                s=a[k][k]
        i+=n*(n+1)//2
    assert i==len(y)



def verify(key,data):
    K,u=field('u',QQ)
    rows,start,blocks=system(479+u,K)
    assert len(rows)==len(data)
    assert all(len(d)>0 and d[-1] and all(type(t) is int for t in d) for d in data)
    assert len(data)==20 and all(min(row)>0 for row in data[3:])
    count=sum(len(row) for row in data[3:])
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




def check(rec):
    m,v,w,y=rec
    assert type(m) is int and 28<=m<479
    caps,tests=parameters(m,v,w)
    rows,_,sizes=system(m,R,caps)
    assert len(y)==len(rows) and all(type(e) is int for e in y)
    pd(y,sizes)
    total={}
    for z,r in zip(y,rows):
        for i,c in r.items():total[i]=total.get(i,0)+z*c
    assert not any(total.values())
    assert len(total)==30
    return len(y),sum(sizes),len(total),tests


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    verify(55,json.loads(Path(__file__).with_name("tail55.json").read_text()))
    total=[0]*3
    caps=[0]*4
    with gzip.open(Path(__file__).with_name("mids55.jsonl.gz"),"rt") as data:
        for m,line in zip(range(28,479),data,strict=True):
            rec=json.loads(line)
            assert rec[0]==m
            *stats,tests=check(rec)
            total=[x+y for x,y in zip(total,stats)]
            for j in tests:caps[j]+=1
    print("451 cases; multipliers, signs, coordinates",total,"caps",caps)
