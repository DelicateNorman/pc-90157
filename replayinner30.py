"""Independent replay with transfers, polarization and explicit high levels."""
from itertools import product
from math import comb, lcm, prod
from fractions import Fraction as Q
from pathlib import Path
import gzip
import json
from replayedges30 import R, Sum, test_signs, excess, alternate, validate, active

def quadratic(M):
    # Positive coefficients of det(tI+M) by the trace recurrence.
    I=range(6)
    B=[[int(i==j) for j in I] for i in I]
    for k in range(1,7):
        D=[[sum(M[i][l]*B[l][j] for l in I) for j in I] for i in I]
        a,r=divmod(sum(D[i][i] for i in I),k)
        assert r==0 and a>0
        B=[[(a if i==j else 0)-D[i][j] for j in I] for i in I]


def test_form(x,row,level,K):
    diag=[Q(a*comb(sum(K)-k,level),comb(k,level)) if level<=min(k,sum(K)-k) else Q(1) for k,a in zip(K,row)]
    g=[s*(sum(K)-k)/18 for k,s in zip(K,x)] if level==1 else [Q(0)]*3
    m=lcm(*(z.denominator for z in diag+g))
    D=[int(v*m) for v in diag]
    h=[int(v*m) for v in g]
    def cost(y):
        total=0
        for i in range(3):
            r,t=y[i],y[i+3]
            z,w=y[i-1 if i else 2],y[(i+2)%3+3]
            l=(i+1)%3
            total+=D[i]*(r*r+t*t)
            if level>min(K[i],K[i-1],sum(K)-K[i],sum(K)-K[i-1]):continue
            total+=m*(row[3+l]*(r*z-t*w)+row[6+l]*(r*w+t*z))
        return total+sum(a*b for a,b in zip(y,h))*sum(a*b for a,b in zip(y,row[9:15]))
    e=[tuple(int(j==i) for j in range(6)) for i in range(6)]
    M=[[cost([x+y for x,y in zip(a,b)])-cost(a)-cost(b) for b in e] for a in e]
    quadratic(M)


def strict(A,B,C,L,U):
    # A t^2 + 2 B t + C < 0
    for s in (L,U):
        assert A*s*s+2*B*s+C<0
    if A<0 and L<-Q(B,A)<U:assert A*C>B*B


def polynomial(limits,row,P):
    # Interpolate in the three coordinates, then consider the full phase
    # interval by a quadratic vertex test after clearing 1+t^2.
    pts=[(lo,(lo+hi)/2,hi) for lo,hi in limits[:3]]
    m=lcm(*(x.denominator for p in pts for x in p))*P.denominator
    pts=[[int(x*m) for x in p] for p in pts]
    def val(x):
        a=sum(row[i]*(m*m-x[i]**2)-row[3+i]*x[i-1]*x[i-2] for i in range(3))
        a+=row[-1]*(sum(s*s for s in x)-int(P*m*m))
        return [a,m*sum(g*z for g,z in zip(x,row[3:6])),m*sum(g*z for g,z in zip(x,row[6:9]))]
    V=[val(x) for x in product(*pts)]
    for r in (1,3,9):
        prev=V.copy()
        for j in range(27):
            if j//r%3==1:V[j]=[4*y-x-z for x,y,z in zip(prev[j-r],prev[j],prev[j+r])]
            else:V[j]=[2*v for v in V[j]]
    for a,b,c in V:
        strict(-c,b,c,*limits[3])
        strict(a-c,b,a+c,*limits[3])


def treecheck(tree,K,eta,P):
    # Normalized dyadic intervals, with an explicit stack.
    todo=[[(0,1)]*4]
    n=m=0
    roots=[(Q(0),Q(v,1000)) for v in eta]+[(Q(-1),Q(1))]
    def endpoints(index):
        return [(u+(v-u)*Q(t,r),u+(v-u)*Q(t+1,r))
                for (u,v),(t,r) in zip(roots,index)]
    for r in tree:
        item=todo.pop()
        if type(r)==int:
            assert 0<=r<4
            i,j=item[r]
            for b in (1,0):
                z=item.copy()
                z[r]=(2*i+b,2*j)
                todo.append(z)
            continue
        lim=endpoints(item)
        if r is None:
            assert sum(v*v for u,v in lim[:3])<P
            n+=1
        else:
            assert len(r)==16 and all(type(a)==int for a in r)
            assert min(r[:3])>0 and r[15]>=0
            for x in product(*lim[:3]):test_form(x,r,1,K)
            for level in range(2,16):test_form([],r,level,K)
            polynomial(lim,r,P)
            m+=1
    assert not todo
    return n,m


def replay(record):
    r,m,e,v,w,hu,p,lp,lines,d,piv,Y,tree=record
    assert r in (5,6,7) and 44<=e<=55
    assert m in (31,32)
    if r>5:
        assert len(lp)==7 and len(lines)==59 and 0<p<300
        stats=scalar(record)
    else:
        assert hu==p==0 and not lp and not lines and not tree
        stats=(0,0,R(1),R(1))
    assert (hu>0)==(r>5)
    assert d>0 and all(type(t) is int for t in [m,r,e,hu,*Y,d,*piv])
    assert len(piv)==[104,106,108,110][r-4]+min(m-30,0) and set(piv)<=set(range(len(Y)))
    assert all(i<j for i,j in zip(piv,piv[1:]))
    Y=[x*d for x in Y]
    for i in piv:Y[i]//=d
    validate(r,m,v,w)
    caps=[R(x,y) for x,y in w]
    edge=R(e,10)
    excess(m,caps[2],edge)
    total=Sum()
    count=pos=0
    for dim,rows in alternate(r,m,edge,caps,hu):
        cs=Y[pos:pos+len(rows)]
        assert len(cs)==len(rows)
        test_signs(dim,cs)
        for x,row in zip(cs,rows,strict=True):
            for t,v0 in row.items():total[t]=total.get(t,0)+x*v0
        pos+=len(rows)
        count+=dim
    assert pos==len(Y) and len(total)==len(piv)
    assert not any(total.values()),(r,m,e,[i for i,v in total.items() if v][:4])
    return pos,count,len(total),*stats


def tail(ks,H,lines):
    m=sum(ks)
    tau=1-R(2,m+1-min(ks))
    G=lambda u:(R(1,3)+tau*u)/(R(1,2)-u+(R(3,2)+3*tau)*u*u)
    x=R(49,20)
    slacks=[]
    for s in range(2,61):
        d=x if s==60 else H
        e=G(d)+(s-1)*G(x)
        A=[];B=[]
        for k,ys in zip(ks,lines[s-2],strict=True):
            def cf(i):
                t=i*(m+1-k+i)
                return R(t-2*i-2,t)
            def upper(deg,i):
                return sum(prod(cf(y) for y in range(i,t))*(1+(deg-2*t)*e/t)
                           for t in range(i,1+deg//2))
            # Combine the five linear inequalities in forward order.
            assert len(ys)==5 and all(type(t) is int for t in ys)
            weights=[]
            for i in range(1,6):
                y=R(ys[i-1],10**6)
                # Record the data here; eliminate the bidiagonal terms by
                # a determinant recurrence below.
                weights.append((y,cf(i),prod(upper(2*k-1,j) for j in range(1,i+1))/i))
            D=[R(0)]*7
            D[6]=R(1)
            for i in (5,4,3,2,1):
                y,c,_=weights[i-1]
                n=upper(2*k,6) if i==5 else weights[i][0]**2*D[i+2]
                D[i]=(2*y-1)*D[i+1]-c*n
                assert D[i]>0
            A.append(weights[0][0]**2*D[2]/D[1])
            B.append(sum(weights[i][2]*D[i+2]*prod(t[1] for t in weights[:i]) for i in range(5))/D[1])
        slacks.append(3*(d+(s-1)*x)-sum(A)-2*s*max(B))
    assert min(slacks)>0
    return min(slacks)/3

def scalar(rec):
    r,m,b,v,w,h,p,l,y,*_=rec
    ks=(r,15-r,m-15);H=R(h,10000);P=R(p,100)
    eta=[-(-t//10**6) for t in v[1:]]
    return *treecheck(rec[-1],ks,eta,Q(p,100)),active(ks,v,H,P,l),tail(ks,H,y)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('inner30.jsonl.gz'),'rt') as f:
        data=list(map(json.loads,f))
    expected={(r,m) for r in (5,6,7) for m in (31,32)}
    assert set(tuple(rec[:2]) for rec in data)==expected and len(data)==len(expected)
    stats=list(zip(*(replay(rec) for rec in data)))
    print(len(data),'transfer records; multipliers, signs, coordinates, null and tangent leaves',
          [sum(a) for a in stats[:5]])
    print('minimum margins, floors times 10^6:',[int(min(a)*10**6) for a in stats[5:]])
