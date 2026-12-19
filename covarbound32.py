"""Bounds at m=40 using signed prices for the last occupations."""
from fractions import Fraction as Q
from math import comb,ceil
from itertools import combinations
from functools import cache
from outerbound32 import direction,up,slopes
from shortsign32 import coeff

eta=Q(127,500)
delta=Q(237,500)

@cache
def active(b,g):
    n=40-b
    assert 1<=b<=7
    rows=[]
    for w in range(2*b+1):
        j=(32-w)//2
        k=j*(n-j+1-w%2)
        a=Q(0)
        if w in (0,2,2*b):
            a=Q(comb(n,j),comb(40,16))
            rows.append((Q(0),w,k-n))
        rows.append((a,w,k))
    # Intersections of two tie lines through a common plane, and axis hits.
    R=up(2*g*b*(40-b)/40)
    best=400
    for sign in (1,-1):
        r=sign*Q(4*b,5)+R
        pts={(Q(0),Q(0))}
        for (a,w,k),(c,y,h) in combinations(rows,2):
            if c!=a:pts.add(((h-k)/(c-a),Q(0)))
            if w!=y:pts.add((Q(0),Q(h-k,sign*(y-w))))
        for (a,w,k),(c,y,h),(f,z,l) in combinations(rows,3):
            det=(c-a)*(z-w)-(f-a)*(y-w)
            if det:
                pts.add((((h-k)*(z-w)-(l-k)*(y-w))/det,
                          sign*((c-a)*(l-k)-(f-a)*(h-k))/det))
        for u,v in pts:
            if min(u,v)>=0:
                best=min(best,u*eta**2+v*r+max(k-u*a-v*sign*w for a,w,k in rows))
    return best

def profile(d,g):
    assert 9<d<10 and 0<g<1
    S=[Q(0)]
    for j in range(1,40):
        p=Q(2,5)+up(g*j*(40-j)/80)/j
        z=j*up(direction(40,d,p) if p<=Q(53,100) else Q(6,25)/(d-1))
        if j>=33:z=min(z,up(active(40-j,g)/d))
        S.append(z)
    S.append(up((360+40*(eta**2-delta))/d))
    for j in range(39,0,-1):S[j]=min(S[j],S[j+1])
    v=slopes(S)
    assert len(v)==40 and all(x>=y>=0 for x,y in zip(v,v[1:]))
    assert all(sum(v[:i])>=S[i] for i in range(41))
    score=ceil(10**10*sum(x*x for x in v))
    assert score<10**10,(g,score)
    return score

def local():
    # 6/25 times the denominator minus (y-1) times the numerator.
    def f(y,p):
        return Q(6,25)*(y*y*(23+2*p)/25-(2*y-1)*p*p)-(y-1)*(p+Q(23,25)*y)*p*(1-p)
    low=100
    for j in range(64):
        for i in range(8):
            def col(k):
                return coeff(lambda p:coeff(lambda y:f(y,p),3+Q(7*i,8),3+Q(7*i+7,8),2)[k],
                             Q(j,64),Q(j+1,64),3)
            low=min(low,*(min(col(k)) for k in range(3)))
    assert low>0,low
    return low

@cache
def counts(d,x,g):
    assert 3<=x<d<=10 and 0<g<1
    cells=0
    for s in range(2,int(496/x)+1):
        e=Q(6,25)*(1/(d-1)+(s-1)/(x-1))
        z0=Q(4*s,5)+up(2*s*g*(e-Q(s,40)))
        t1=d+(s-1)*x
        c=(1+(s-1)*x/d)/20
        h=min(16*e,s-1+Q(96,25)/(t1/s-1))
        b=lambda i:1-Q(2*(i+1),i*(25+i))
        B=[Q(0)]*17
        for i in range(15,0,-1):B[i]=1+b(i)*B[i+1]+Q(31-2*i,i)*e
        def valid(a,r):
            z,t=z0,t1
            for i in range(1,17):
                z=min((32-2*i)*e,B[i]*z/t)
                if i==1:
                    if r is not None:z=min(z,z0-c+h*r*up(1/t1))
                    t+=a*a
                t=Q(int((t-1-z/i)*10**10/b(i)),10**10)
                if t<=0:return False
            return True
        if valid(0,None):
            cells+=1
            continue
        assert valid(3,None),s
        cells+=1
        pending=[(Q(0),Q(3))]
        while pending:
            a,r=pending.pop()
            if valid(a,r):cells+=1
            else:
                assert r-a>Q(1,2**16),(s,x,g,a,r)
                v=(a+r)/2
                pending.extend([(a,v),(v,r)])
    return int(496/x)-1,cells
