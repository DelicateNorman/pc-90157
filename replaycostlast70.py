"""Independent scalar checks by interpolation and affine minimization."""
from fractions import Fraction as Q
from math import comb,isqrt
from closeparams70 import floors as prices,ceilings,triples,thresholds,ranges as branches,params

def bern(fn,x,y,n,sub=1):
    # Convert each polynomial on a subinterval by forward differences.
    out=[]
    for j in range(sub):
        vals=[fn(x+(y-x)*Q(j*n+i,n*sub)) for i in range(n+1)]
        poly=[0]*(n+1)
        base=[Q(1)]
        for k in range(n+1):
            for i,a in enumerate(base):poly[i]+=a*vals[0]
            vals=[b-a for a,b in zip(vals,vals[1:])]
            base=[(a*n-b*k)/(k+1)for a,b in zip([0]+base,base+[0])]
        out.extend(sum(poly[r]*Q(comb(i,r),comb(n,r)) for r in range(i+1))for i in range(n+1))
    return out

def upper(x):
    # Round to a binary grid.
    assert x>=0
    return Q(1+isqrt((x.numerator<<60)//x.denominator),1<<30)

def check_floor(i,h,inc=0):
    if i in (12,17,22,23,24,26,27,28,29,30,31):return check_floor12(i,h,inc)
    p=[2*t for t in triples[i]]
    ell,target,vec=prices[i][h]
    assert ell==branches[i][h][0] and len(vec)==9 and min(vec)>0
    cut=Q(ell,100)
    tau=Q(34-min(triples[i]),36-min(triples[i]))
    e=(Q(1,3)+tau*cut)/(Q(1,3)+Q(3,2)*(cut-Q(1,3))**2+3*tau*cut**2)
    om=upper(e**2-e/35)
    g=Q(34,35)
    cap,ymax=[[Q(k,1000)for k in r]for r in ceilings[i]]
    excess=sum(ymax)-3*cut
    spread=e*70-2
    assert excess>=0 and spread>=0 and min(ymax)>2*excess
    dmin=[1+y-excess-u*e for y,u in zip(ymax,p)]
    args=[]
    for a in range(3):
        s,b=sorted(set(range(3))-{a})
        n=p[s]+p[b]
        w=Q(p[b]-3,n-6)
        def avg(r):return w*r(p[s])+(1-w)*r(p[b])
        k=avg(lambda u:Q(comb(u-2,2),comb(n-4,2)))
        kk=(w*comb(p[s]-1,3)-(1-w)*comb(p[b]-1,3))/(3*k*comb(n-2,3))
        v=kk+Q(p[b]-1,n-2)
        assert 0<v<1 and 0<w<1
        N=comb(n,2)
        T=v*comb(p[s],2)+(1-v)*comb(p[b],2)
        m=T/N
        sig=avg(lambda u:Q(comb(u,4),comb(n,4)))-6*k*m
        xhi=v*ymax[s]+(1-v)*ymax[b]
        xlo=xhi-max(v,1-v)*excess
        cm=(T-xlo)/(N-cap[a]);cn=(T-xhi)/N
        assert 0<dmin[a]<cap[a]<N and 0<cn<cm<xlo/cap[a]
        r,t,l=[Q(vec[j+a],10000)for j in (0,3,6)]
        H=Q((p[a]+4)*(68-p[a]),140)
        assert H<=Q(324,35)
        ca=sig+6*k*cm
        lower=ca+2*k*g*(xlo/cap[a]-cm)
        assert lower>0
        def penalty(q):
            d=2*g+16*k*k*((g*q+om*upper(H))**2+comb(p[a]+4,2)*e**2)
            return (H-q*q)*r*r*d-2*r*q*q*lower
        maximum=max(bern(penalty,Q(0),Q(31,10),4,32))
        args.append((s,b,v,w,cm,cn,r,l,ca,H,k,maximum,m))
    def affine(y,z):
        R=[]
        for j in range(3):
            t=Q(vec[j+3],10000)
            var=(p[j]*e-z[j])*(z[j]-2+(70-p[j])*e)
            E=upper((ymax[j]-excess)*excess)
            R.append((y[j]*y[j]+(z[j]-1-2*e)*y[j])-var/4
                     -(y[j]+z[j]/2-t)**2-2*om*E)
        total=0
        for a,(s,b,v,w,cm,cn,r,l,ca,H,k,maximum,m) in enumerate(args):
            x=v*y[s]+(1-v)*y[b];d=1+y[a]-z[a]
            err=2*k*om*upper(cap[a])*H*upper(1/dmin[a])*(x-cn*dmin[a])
            dc=ca*d+2*k*g*(x-cm*d)
            gain=2*r*(w*R[s]+(1-w)*R[b]-dc*H-err)-d*maximum
            gain+=l*(2*x-d*(2*m+l))/4
            total+=gain*((10,10,19)[a] if i==30 else 1 if i==31 else (1,2,5)[a] if i==28 else (2,3,8)[a] if i in (27,29) else (1,2,6)[a] if i==26 else (4,7,21)[a] if i==22 else 1+(a==2)*(4 if i in (17,23) else 1))
        return total
    zmax=[v*e for v in p]
    base=affine(ymax,zmax)
    dy=[];dz=[]
    for a in range(3):
        shift=[int(j==a)for j in range(3)]
        dy.append(affine([z-j for z,j in zip(ymax,shift)],zmax)-base)
        dz.append(affine(ymax,[z-j for z,j in zip(zmax,shift)])-base)
    low=base+min(0,*dy)*excess+min(dz)*spread
    assert low>Q(target+inc,10),(i,h,float(low))
    return low

def odd(n):
    shift={11:Q(5),13:Q(4),15:Q(49,6),17:Q(85,6),19:Q(97,6),21:Q(85,6),23:Q(24),25:Q(33),27:Q(38),29:Q(39),31:Q(239,6),33:Q(335,6),35:Q(407,6),37:Q(455,6),39:Q(479,6)}[n]
    def val(j,r):
        return sum((-1)**k*comb(n-j,k)**2*comb(j,r-k)for k in range(r+1))
    return max(val(j,3)+shift*(val(j,1)-Q(n*n,70))for j in range(1,n+1,2))

def scalar(i,w):
    if i in (12,17,22,23,24,26,27,28,29,30,31):return scalar12(i,w)
    if not params[i]:
        assert not prices[i] and branches[i]==[(0,thresholds[i][2])]
        return
    from replayclose70 import orbital
    j=triples[i]
    n,cap,m,(intercept,slope),z=params[i]
    slope=Q(slope,100)
    assert min(intercept,slope)>0
    assert min(z+cap+m)>0 and len(z)==8
    if prices[i]:assert all(Q(*t)*1000<=v for t,v in zip(w,sum(ceilings[i],[]),strict=True))
    for k,v,c in zip(j,cap[:3],m,strict=True):
        p=2*k
        assert v*odd(p+1)<c*c
        for a in range(4):
            assert 2*(67-p)*(a*(65-p+a)-(66-p))<=a*(a-1)*(66-p+a)*(65-p+a)
    K=Q(n,100)
    H=sum(Q(k*(36-k),105) for k in j)-Q(thresholds[i][1],1000)
    X=Q(thresholds[i][2],100)
    prev=0
    assert len(branches[i])==len(prices[i])+1
    for k,(b,c) in enumerate(branches[i]):
        t=Q(b,100) if b else H
        assert prev<t<K and t<=H
        orbital(t,Q(c,100),j)
        prev=t
    assert prev==H and Q(branches[i][-1][1],100)==X
    R=cap[-1];h=Q('0.11')
    tau=1-Q(2,36-min(j));L=69*h*h+Q(2*max(j)-1,3)*(Q(1,3)-2*h)
    rhs=intercept+slope*R
    t0=Q((1000*(K*rhs-2*L*R))//(rhs+Q(4,9)*R),1000)
    assert X<t0<K and (K-t0)*rhs>=(2*L+4*t0/9)*R
    # Both affine comparisons tested unconditionally.
    def gap(t,last):
        d=Q(1,3)+Q(3,2)*(t-Q(1,3))**2+3*tau*t**2
        num=Q(1,3)+tau*t
        w=(t-h)**2;r=w*(K-t)
        diag=2*w*w*(num-d/35)
        if not last:return (intercept+slope*r)*d-diag
        return ((intercept+slope*R)*d-diag)*(t-X)-(4*num*w+(2*L+Q(4,9)*(K+X-t))*d)*(R-r)
    for tag in (0,1):
        vals=bern(lambda t:gap(t,tag),t0,K,7,16)
        assert min(vals)>0
        print('Bernstein minimum',i,tag,float(min(vals)))
    for j in range(len(prices[i])):print('alternative floor',i,j,float(check_floor(i,j)))


def check_floor12(i,h,inc=0):
    p=[2*t for t in triples[i]]
    ell,target,vec=prices[i][h]
    assert ell==branches[i][h][0] and len(vec)==9 and min(vec)>0
    cut=Q(ell,1000)
    tau=Q(34-min(triples[i]),36-min(triples[i]))
    e=(Q(1,3)+tau*cut)/(Q(1,3)+Q(3,2)*(cut-Q(1,3))**2+3*tau*cut**2)
    om=upper(e**2-e/35)
    g=Q(34,35)
    cap,ymax=[[Q(k,1000)for k in r]for r in ceilings[i]]
    excess=sum(ymax)-3*cut
    spread=e*70-2
    assert excess>=0 and spread>=0 and min(ymax)>2*excess
    dmin=[1+y-excess-u*e for y,u in zip(ymax,p)]
    args=[]
    for a in range(3):
        s,b=sorted(set(range(3))-{a})
        n=p[s]+p[b]
        w=Q(p[b]-3,n-6)
        def avg(r):return w*r(p[s])+(1-w)*r(p[b])
        k=avg(lambda u:Q(comb(u-2,2),comb(n-4,2)))
        kk=(w*comb(p[s]-1,3)-(1-w)*comb(p[b]-1,3))/(3*k*comb(n-2,3))
        v=kk+Q(p[b]-1,n-2)
        assert 0<v<1 and 0<w<1
        N=comb(n,2)
        T=v*comb(p[s],2)+(1-v)*comb(p[b],2)
        m=T/N
        sig=avg(lambda u:Q(comb(u,4),comb(n,4)))-6*k*m
        xhi=v*ymax[s]+(1-v)*ymax[b]
        xlo=xhi-max(v,1-v)*excess
        cm=(T-xlo)/(N-cap[a]);cn=(T-xhi)/N
        assert 0<dmin[a]<cap[a]<N and 0<cn<cm<xlo/cap[a]
        r,t,l=[Q(vec[j+a],10000)for j in (0,3,6)]
        H=Q((p[a]+4)*(68-p[a]),140)
        assert H<=Q(324,35)
        ca=sig+6*k*cm
        lower=ca+2*k*g*(xlo/cap[a]-cm)
        assert lower>0
        def penalty(q):
            d=2*g+Q(400,(47,47,32)[a] if i==30 else 50 if i==31 else (25 if a==2 else 50) if i in (27,28) else 34 if i in (22,23,26,29) else 31)*k*k*((g*q+om*upper(H))**2+comb(p[a]+4,2)*e**2)
            if i in (23,26,27,28,29,30,31):
                d-=16*k*k*Q(100,(47,47,32)[a] if i==30 else 50 if i==31 else (50,50,25)[a] if i in (27,28) else 34)*(H*(1-om/(2 if i>=26 else 1))-q*q)/(N/dmin[a]-1)
                bonus=4*r*k*om*(xhi/dmin[a]-cn)*q*upper(H)
                return r*((H-q*q)*r*d-2*q*q*lower)+bonus
            return (H-q*q)*r*r*d-2*r*q*q*lower
        maximum=max(bern(penalty,Q(0),Q(31,10),4,192 if i in (23,26,27,28,29,30,31) else 96))
        args.append((s,b,v,w,cm,cn,r,l,ca,H,k,maximum,m))
    def affine(y,z):
        R=[]
        for j in range(3):
            t=Q(vec[j+3],10000)
            var=(p[j]*e-z[j])*(z[j]-2+(70-p[j])*e)
            E=upper((ymax[j]-excess)*excess)
            R.append((y[j]*y[j]+(z[j]-1-2*e)*y[j])-var/4
                     -(y[j]+z[j]/2-t)**2-2*om*E)
        total=0
        for a,(s,b,v,w,cm,cn,r,l,ca,H,k,maximum,m) in enumerate(args):
            x=v*y[s]+(1-v)*y[b];d=1+y[a]-z[a]
            err=0 if i in (23,26,27,28,29,30,31) else 2*k*om*H*(x-cn*d)
            dc=ca*d+2*k*g*(x-cm*d)
            gain=2*r*(w*R[s]+(1-w)*R[b]-dc*H-err)-d*maximum
            gain+=l*(2*x-d*(2*m+l))*Q((47,47,32)[a] if i==30 else 50 if i==31 else (25 if a==2 else 50) if i in (27,28) else 34 if i in (22,23,26,29) else 31,100)/(1-dmin[a]/comb(70-p[a],2))
            total+=gain*((10,10,19)[a] if i==30 else 1 if i==31 else (1,2,5)[a] if i==28 else (2,3,8)[a] if i in (27,29) else (1,2,6)[a] if i==26 else (4,7,21)[a] if i==22 else 1+(a==2)*(4 if i in (17,23) else 1))
        return total
    zmax=[v*e for v in p]
    base=affine(ymax,zmax)
    dy=[];dz=[]
    for a in range(3):
        shift=[int(j==a)for j in range(3)]
        dy.append(affine([z-j for z,j in zip(ymax,shift)],zmax)-base)
        dz.append(affine(ymax,[z-j for z,j in zip(zmax,shift)])-base)
    low=base+min(0,*dy)*excess+min(dz)*spread
    assert low>Q(target+inc,1000),(i,h,float(low))
    return low

def scalar12(i,w):
    if not params[i]:
        assert not prices[i] and branches[i]==[(0,thresholds[i][2])]
        return
    from replayclose70 import orbital
    j=triples[i]
    n,cap,m,(intercept,slope),z=params[i]
    slope=Q(slope,100)
    assert min(intercept,slope)>0
    assert min(z+cap+m)>0 and len(z)==8
    if prices[i]:assert all(Q(*t)*1000<=v for t,v in zip(w,sum(ceilings[i],[]),strict=True))
    for k,v,c in zip(j,cap[:3],m,strict=True):
        p=2*k
        assert v*odd(p+1)<c*c
        for a in range(4):
            assert 2*(67-p)*(a*(65-p+a)-(66-p))<=a*(a-1)*(66-p+a)*(65-p+a)
    K=Q(n,100)
    H=sum(Q(k*(36-k),105) for k in j)-Q(thresholds[i][1],1000)
    X=Q(thresholds[i][2],100)
    prev=0
    assert len(branches[i])==len(prices[i])+1
    for k,(b,c) in enumerate(branches[i]):
        t=Q(b,1000) if b else H
        assert prev<t<K and t<=H
        orbital(t,Q(c,100),j)
        prev=t
    assert prev==H and Q(branches[i][-1][1],100)==X
    R=cap[-1];h=Q('0.11')
    tau=1-Q(2,36-min(j));L=69*h*h+Q(2*max(j)-1,3)*(Q(1,3)-2*h)
    rhs=intercept+slope*R
    t0=Q((1000*(K*rhs-2*L*R))//(rhs+Q(4,9)*R),1000)
    assert X<t0<K and (K-t0)*rhs>=(2*L+4*t0/9)*R
    # Both affine comparisons tested unconditionally.
    def gap(t,last):
        d=Q(1,3)+Q(3,2)*(t-Q(1,3))**2+3*tau*t**2
        num=Q(1,3)+tau*t
        w=(t-h)**2;r=w*(K-t)
        diag=2*w*w*(num-d/35)
        if not last:return (intercept+slope*r)*d-diag
        return ((intercept+slope*R)*d-diag)*(t-X)-(4*num*w+(2*L+Q(4,9)*(K+X-t))*d)*(R-r)
    for tag in (0,1):
        vals=bern(lambda t:gap(t,tag),t0,K,7,16)
        assert min(vals)>0
        print('Bernstein minimum',i,tag,float(min(vals)))
    for j in range(len(prices[i])):print('alternative floor',i,j,float(check_floor12(i,j)))



if __name__=="__main__":
    from replayclose70 import source
    for i,(_,_,_,w,_) in enumerate(source()):
        if i<30:continue
        scalar(i,w)
        print("checked",i,flush=True)
