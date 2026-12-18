"""Independent exact replay by inversion, Hodge lifts and real-root counts."""
from itertools import combinations_with_replacement as pairs, permutations
from math import comb as C, factorial
from fractions import Fraction as Q
from functools import lru_cache
from sympy import Matrix, Poly, Rational as R, cancel, symbols
import json
from pathlib import Path
from verifyupper28 import scalar,verify

# Bounds in actual degree order
caps={'455':(3404,3486,3486),'356':(3143,3583,3673),'239':(2572,3143,3572),'248':(2572,3448,3688),'257':(2572,3616,3733),
      '266':(2572,3710,3710),'338':(3143,3143,3665),'347':(3143,3423,3699),
      '446':(3409,3409,3660)}

def val(a,b,c):
    def ratio(k):return Q(factorial(14-k//2),factorial(k//2))
    return ratio(a)*ratio(b)*ratio(c)/factorial(14)

@lru_cache(None)
def data(a,b,j):
    # Forward elimination using squared move lengths, then invert the lift.
    traces=[]
    for i in range(min(a,b)+1):
        y=C(b-j,i)*C(a+i-j,i)
        traces.append((-1)**i*(y-sum((-1)**l*C(b-l,i-l)*t for l,t in enumerate(traces))))
    n=min(a,b,28-a,28-b)+1
    mat=Matrix([[Q(C(a-k,i-k)*C(b-k,i-k),C(28-2*k,i-k)) if k<=i else 0
                 for k in range(n)] for i in range(n)])
    h=[Q(t) for t in mat.inv()*Matrix(traces[:n])]
    return traces,h

def replay(key,raw,tag,scale,old):
    D=[2*int(i) for i in tag]
    relative=key[0] in 'AB'
    def bound(a,b,c):
        code=''.join(str(x//2) for x in sorted((a,b,c)))
        if code[0] in '01' or code.startswith('22'):return val(a,b,c)
        return val(a,b,c)*old[code]
    def trans(a,b,c):
        if relative or sorted((a,b,c))==D:return val(a,b,c)
        return bound(a,b,c)/scale
    ds=sorted(set(D))
    limits=dict(zip(D,[Q(x,1000) for x in caps[tag]]))
    f=val(*D)
    Fmin=f*scale
    columns=[None]+[(a,b,j) for a,b in pairs(ds,2) for j in range(a+1)
                    if (a!=b or j%2==0) and a+b-j<=28]
    weights={}
    for row in raw:
        if row[0] in ('M','P'):
            x=row[-1]
            n=next(i for i in (1,2,3) if i*(i+1)//2==len(x))
            w=Matrix.zeros(n)
            for (i,k),z in zip(pairs(range(n),2),x):w[i,k]=w[k,i]=z
            assert w.is_positive_definite
        else:w=row[-1]
        weights[tuple(row[:-1])]=w
    scores={}
    for name in columns:
        p,q,l=name or (0,0,0)
        one=Q(int(not name))
        t,h=data(p,q,l)
        def T(a,b,i):
            return Q(t[i] if sorted([a,b])==[p,q] else 0)
        def M(a,b,i):
            return h[i] if sorted([a,b])==[p,q] else Q(0)
        def S(a,b,r):
            return sum((-1)**k*C(b-k,r)*T(a,b,k) for k in range(min(a,b)+1))
        F=S(*D[:2],0)
        def Z(a,b,r):
            x=28+a if a<0 else a
            y=28+b if b<0 else b
            return sum((-1 if a*b<0 else 1)**i*C(x-i,r-i)*C(y-i,r-i)*M(abs(a),abs(b),i)
                       /C(28-2*i,r-i) for i in range(min(r,abs(a),abs(b),28-abs(a),28-abs(b))+1))
        def op(b,r):
            slots=D.copy()
            slots.remove(b)
            a,c=slots
            # Signed geometric mean on each string.
            cross=0
            if (p,q)==(a,c) and l<=r:
                cross=(-1)**l*C(a+c-r-l,r-l)*C(a+c-2*r,a-r)
            U=Matrix([[S(c,a,r),cross],[cross,S(a,c,r)]])
            n=[C(a,r),C(c,r),C(28-b,r)]
            J=Matrix(n)
            V=Matrix.zeros(3)
            V[:2,:2]=U
            if r<=2 or not relative:
                W=J*J.T
                W[2,:]=Matrix.zeros(1,3);W[:,2]=Matrix.zeros(3,1)
                B=(V-F*W/n[-1])/Fmin+one*J*J.T/n[-1]
                B*=1 if r==1 else limits[b] if r==2 else bound(b,r,28-b-r)
            else:
                V[:2,2]=F*J[:2,:];V[2,:]=F*J.T
                B=val(b,r,28-b-r)*V/f
            I=(a,c,-b)
            return B-Matrix([[Z(i,j,r) for i in I] for j in I]),U,n
        score=Q(0)
        for (mode,*args),w in weights.items():
            if mode=='P':
                score+=Q((w*op(*args)[0]).trace())
                continue
            if mode=='M':
                i,=args
                block=[x for x in ds if min(x,28-x)>=i]
                score+=Q((w*Matrix([[M(a,b,i) for a in block] for b in block])).trace())
                continue
            if mode=='one':
                i,=args
                y=sum(T(i,j,1) for j in D)-one*i
            elif mode=='f':y=S(*args,0)-F
            elif mode=='F':y=F-Fmin*one
            elif mode=='t':y=T(*args)
            elif mode=='tr':
                a,b,r,i=args
                y=trans(a-r,b+r,28-a-b)*Z(-b,i,r)-f*T(a,i,r)
            elif mode=='diag':
                i,=args
                y=(val(i,i,28-2*i)*F/f if relative else bound(i,i,28-2*i)*one)-S(i,i,0)
            else:
                assert mode=='atom'
                b,=args
                slots=D.copy();slots.remove(b)
                _,V,n=op(b,2)
                u=Q(n[0]+n[1],2)
                y=Q(sum(V))/4/Fmin-(F/Fmin-one)*u*u/n[2]
                usq=sum(T(i,j,2) for i in slots for j in slots)/4
                ud=sum(Z(i,-b,2) for i in slots)/2
                ut=sum((i-1)*T(i,j,1) for i in slots for j in slots)/4
                # Match the occupation convention off the constraint plane.
                ut-=sum((i-1)*(sum(T(i,j,1) for j in D)-i*one) for i in slots)/4
                obs=[378*one,u*one,n[-1]*one,27*sum(slots)*one/2,usq,ud,ut,int(key[-1])*one]
                y-=sum(R(x,10**8)*z for x,z in zip(scalar[key+'_'+str(b)],obs))
            score+=w*y
        scores[name]=score
    return scores


def audit(cert):
    orig=verify(cert)
    count=0
    ratios={}
    for step,tag,target in zip('ABCDEFGHIJKL','455 356 356 248 257 266 338 446 239 347 356 347'.split(),
                               ['1.07','1.07','1.04',1,1,1,1,1,1,'1.01','1.022',1],strict=True):
        if step=='C':ratios={k:Q('1.07') for k in caps}
        tests=[k for k in cert if k[0]==step]
        assert len(tests)==(2 if step in 'GHJL' else 1)
        for key in tests:
            y=replay(key,cert[key],tag,Q(target),ratios)
            assert set(orig[key])==set(y)
            for t,v in y.items():
                assert orig[key][t]==v,(key,t,orig[key][t]-v)
            count+=len(y)
        if ratios:ratios[tag]=Q(target)
    print("all",count,"coordinates agree; final ratios",ratios)


def sign_audit(key):
    from sympy import intervals, together
    # Separate the u-axis at every change in the active upper bound,
    # location of the minimizer or sign of a candidate minimum.
    x,y=symbols('x y')
    p,q,v,z,g,h,w,i=[R(k,10**8) for k in scalar[key]]
    m=14-int(key[3:])//2
    L,K,U,cap={
       'I18':(R(27,20),R('25.204287'),R('2.215'),R('3.572')),
       'G16':(R(749,550),R('28.95835'),R('2.572'),R('3.665')),
       'L6':(R(36,53),R('40.539199'),R('3.421'),R('3.143')),
       'L8':(R(22,25),R('37.223995'),R('3.1355'),R('3.423')),
       'L14':(R(14308,11871),R('32.13606'),R('2.8575'),R('3.699')),
       'J14':(R(20800,17271),R('32.13606'),R('2.8575'),R('3.699')),
       'K6':(R(3600,5621),R('42.103134'),R('3.6085'),R('3.143')),
       'H12':(R(2889,2500),R('35.056814'),R('3.143'),R('3.660'))
    }[key[0]+key[3:]]
    cut=R(11,10) if key[0]=='L' else R(6,5)
    ends=[0,cut,U]
    if w:ends.insert(1,-z/w)
    n=0
    for lo,hi in zip(ends,ends[1:]):
        upper=z+w*(lo+hi)/2>0
        for bottom in ([0,1] if upper else [0]):
            top=[1+(m-1)*L*x/(m+1-L),1+(m-1)*K/(4*m*x),cap]
            if upper and not bottom:top.append(1+0*x)
            if not upper:
                t=(y+1-L*(1+x))/(2-L)
            else:
                t=(m-y)/(m-1) if bottom else (1+y)/2
            rhs=p+q*x+v*y+z*t+g*x*x+h*x*y+w*x*t+(i if lo>=cut else 0)
            if not lo and not bottom:assert rhs.subs({x:0,y:0})<0
            G=Poly(x**2-y*rhs,y)
            a,b,c=G.all_coeffs()
            tests=[a,4*a*c-b*b,G.eval(bottom),2*a*bottom+b]
            for d in top:tests.extend([G.eval(d),2*a*d+b])
            tests.extend(u-vv for u,vv in pairs(top,2) if u!=vv)
            nums=[Poly(together(t).as_numer_denom()[0],x) for t in tests if t!=0]
            roots=intervals(nums,eps=R(1,10**12),inf=lo,sup=hi)
            samples=[]
            x0=lo
            for (u,vv),_ in roots:
                if x0<u:samples.append((u+x0)/2)
                else:assert u==vv==x0==lo
                x0=vv
            if x0<hi:samples.append((x0+hi)/2)
            else:assert roots[-1][0]==(hi,hi)
            for val in samples:
                D=min(r.subs(x,val) for r in top)
                X,Y,Z=[u.subs(x,val) for u in (a,b,c)]
                values=[bottom,D]
                if X>0 and bottom<-Y/(2*X)<D:values.append(-Y/(2*X))
                assert all(X*u*u+Y*u+Z>=0 for u in values)
                n+=1
    return n

def corrupt(cert):
    from copy import deepcopy
    from verifyupper28 import value,prepare,pairs
    for key in cert:
        bad=deepcopy(cert[key])
        tag='M' if key in ['A0','D0'] else 'F'
        if tag=='M':next(r for r in bad if r[0]==tag)[-1][0]=0
        else:next(r for r in bad if r[0]==tag)[-1]=10**20
        _,_,U,_,cols=prepare(key)
        try:
            v={c:value(key,bad,c) for c in cols}
            assert v[None]+sum(max(v[t] for t in cols[1:] if t[:2]==pair) for pair in pairs(U))<0
        except AssertionError:continue
        raise RuntimeError(key)
    print('sixteen altered certificates rejected')
if __name__=='__main__':
    cert=json.loads(Path(__file__).with_name('upper28.json').read_text())
    audit(cert)
    for k in scalar:print(k,'root cells',sign_audit(k))
    corrupt(cert)
