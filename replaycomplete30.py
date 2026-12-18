"""Independent transfer replay for thirty fermions in all remaining dimensions."""
from fractions import Fraction as Q
from math import comb as C, comb, lcm
from itertools import product
from functools import cache
from pathlib import Path
import gzip
import json
from replayedges30 import R, Sum, test_signs, validate, excess
from replayinner30 import quadratic, strict
from replaypurity30 import augmented, tail


def test_form(x,row,level,K):
    diag=[Q(a*comb(sum(K)-k,level),comb(k,level)) if level<=min(k,sum(K)-k) else Q(1) for k,a in zip(K,row)]
    g=[s*(sum(K)-k)/18 for k,s in zip(K,x)] if level==1 else [Q(0)]*3
    g[-1]*=6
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


def polynomial(limits,row,P):
    # Interpolate in the three coordinates, then consider the full phase
    # interval by a quadratic vertex test after clearing 1+t^2.
    pts=[(lo,(lo+hi)/2,hi) for lo,hi in limits[:3]]
    m=lcm(*(x.denominator for p in pts for x in p))*P.denominator
    pts=[[int(x*m) for x in p] for p in pts]
    def val(x):
        a=sum(row[i]*(m*m-x[i]**2)-row[3+i]*x[i-1]*x[i-2] for i in range(3))
        a+=row[-1]*(x[0]**2+x[1]**2+6*x[2]**2-int(P*m*m))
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
            assert sum(x*y*y for x,(u,y) in zip((1,1,6),lim[:3]))<P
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


@cache
def leaves(ks,eta,P,raw):
    return treecheck(json.loads(raw),ks,eta,P)


def active(ks,H,P,lp,rho):
    from math import isqrt
    m=sum(ks)
    tau=1-R(2,m+1-min(ks))
    def up(t):return R(isqrt(int(t*10**20))+1,10**10)
    assert H>=2 and 0<tau<1
    U=H+3*tau*H**2
    V=1-tau+6*tau*H
    W=(3*H-1)**2
    S=[R(0)]*(m+1)
    price0=S.copy()
    shift=S.copy()
    def occupation(n,step):
        y=max(R(1,3),1-R(15,m)-step/n)
        s=(1-y)/2
        assert y<1
        a=tau+(1-tau)*s
        b=tau+(1-tau)*y
        cap=2*s*(1-s)/a+y*(1-y)/b
        rise=tau*(1/a**2-1/b**2)/(1-tau)
        assert 0<cap<1 and rise>=0
        square=U/(V+W/cap)
        root=up(square)
        low=root-R(1,10**10)
        assert low**2<=square<root**2
        return n*root,low*W*rise/(2*cap*(V*cap+W))
    def value(i,j):
        return R(C(i+j,i)*C(m-j,i),C(m,i))
    moves=[value(i-1,j)/value(i,j) for i,j in (ks[:2],ks[1::-1])]
    for d,row in enumerate(lp):
        n=m-d
        a,b,c,u,rate,e,f,h,t=[R(x,10**8) for x in row]
        assert min(rate,e,f,h,t)>=0
        shift[n]=up(d*n*rho/(2*m))
        bound=2*d-R(30*d,m)+2*shift[n]
        for i,k in enumerate(ks):
            for b0 in range(2*n+1):
                w=2*k-b0
                if not 0<=w<=2*d:continue
                for degree in range(b0%2,min(b0,2*n-b0)+1,2):
                    j=(b0-degree)//2
                    gain=R(j*(n-degree+1-j),n)
                    creation=R((j+1)*(n-degree-j),n)
                    price=[a,b,c][i]+u*w
                    if i==2:
                        price+=rate*w
                        price-=creation*(moves[0]*e+moves[1]*f)
                    else:price+=gain*(e,f)[i]
                    if degree==0:
                        # Vacuum and fully occupied outside determinants
                        # occur in both inequalities, just once in each.
                        if w==0 or w==2*d:
                            price+=(h+t)*R(C(n,j),C(m,k))*(6 if i==2 else 1)
                        elif i==2:
                            if w==2:price+=6*h*R(C(n,j),C(m,k))
                            if 2*d-w==2:price+=6*t*R(C(n,j),C(m,k))
                    assert gain<=price,(m,i,k,d,w,degree)
        lin=up((a+b+c+bound*rate+2*d*u+(h+t)*P)*n/3)
        S[n],price0[n]=min(occupation(n,shift[n]),(lin,n*rate/(3*lin)))
    # Supporting vector obtained by maximal slopes. The omitted-count
    # multipliers are applied only at strict drops, including the last.
    j=0;weights=[]
    while j<m:
        t,i=max(((S[i]-S[j])/(i-j),i) for i in range(j+1,m+1))
        weights.extend([max(R(0),t)]*(i-j))
        j=i
    assert all(sum(weights[:i])>=S[i] for i in range(1,m+1))
    square=sum(t*t for t in weights)
    cost=R(0)
    a=R(0);coeff=[]
    for i in reversed(range(m)):
        diff=weights[i]-(weights[i+1] if i+1<m else 0)
        assert diff>=0
        a+=diff*price0[i+1]
        coeff.append(a)
        cost+=diff*(S[i+1]-price0[i+1]*shift[i+1])
    dev=sum((x-y)**2 for i,x in enumerate(coeff) for y in coeff[:i])/m
    total=cost+up(dev*rho/2)
    assert min(total,square)<H
    return H-min(total,square)


def replay(record):
    r,m,e,v,w,hu,p,lp,lines,d,piv,Y,tree,lo,hi,xi=record
    assert all(type(a) is int for a in [lo,hi,xi,p]) and 0<=lo<hi<=30000
    assert r in (5,6,7) and 44<=e<=55
    assert m in range(37,42)
    if hu:
        assert len(lp)==m and r==7 and xi>100 and len(lines)==59 and 0<p<300
        stats=scalar(record)
    else:
        assert hu==p==xi==0 and not lp and not lines and not tree
        stats=(0,0,R(1),R(1))
    assert hu>=0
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
    for dim,rows in augmented(r,m,edge,caps,hu,xi,lo):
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


def scalar(rec):
    r,m,b,v,w,h,p,l,y,*_=rec
    ks=(r,15-r,m-15);H=R(h,10000);P=R(p,100)
    eta=[-(-t//10**6) for t in v[1:]]
    return (*leaves(ks,tuple(eta),Q(p,100),json.dumps(rec[12])),
            active(ks,H,P,l,R(rec[14],1000)),tail(ks,H,y,R(rec[15],100)))


def coverage(data):
    expected={(r,m) for r in (5,6,7) for m in range(37,42)}
    assert set(tuple(rec[:2]) for rec in data)==expected
    for r,m in expected:
        end=0
        for a,b in sorted(t[13:15] for t in data if t[:2]==[r,m]):
            assert a==end and b>a
            end=b
        assert end==30000


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    with gzip.open(Path(__file__).with_name('complete30.jsonl.gz'),'rt') as f:
        data=list(map(json.loads,f))
    coverage(data)
    stats=list(zip(*(replay(rec) for rec in data)))
    print(len(data),'transfer records; multipliers, signs, coordinates, null and tangent leaves',
          [sum(a) for a in stats[:5]])
    print('minimum margins, floors times 10^6:',[int(min(a)*10**6) for a in stats[5:]])
