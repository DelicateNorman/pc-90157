"""Independent Newton recursion and rational substitution tests."""
from collections import defaultdict
from fractions import Fraction as R
from functools import cache
from math import comb as C
from replaypowerkernel32 import DEN,positive
from replayharmonicphase70 import approx,V,W,V2,W2,V3,W3,V4,W4
U={33:[0,17095371816076,0,-8305533824219,0,1190632293448,0,-75018213642,0,1965035795],
   34:[0,17094759921654,0,-8302657050552,0,1188591416268,0,-74566250637,0,1934331726]}
V5=[0,8499995644300,0,-1023517447606,0,36953817865,0,-629271017,0,5500779]
W5=[9999944703896,0,-3612192486227,0,217227795735,0,-5151679769,0,56306660,0]
mixes=[(50,V4,W4),(60,V2,W2),(70,V3,W3),(76,V,W),(85,V5,W5)]
prices={33:[(96795,24570,199),(95394,29069,404),(93746,33349,732),(92640,35801,1002),(90819,39299,1530)],
     34:[(96806,24530,195),(95411,29023,397),(93769,33300,720),(92667,35749,985),(90853,39245,1504)]}

def expression(m,f,h):
    g=U[m]
    factor=R(1067 if m==33 else 1070,1000)
    b=factor*R(m-2,m)-1
    c=factor*R(2*m-6,m)-1
    Z=C(m,16)
    def add(out,key,x,*powers):
        if 1 in powers:return
        key=tuple(sorted(key+tuple(p for p in powers if p>2)))
        out[key]+=x*m**powers.count(0)


    @cache
    def subset(size,k):
        # kth derivative of the elementary symmetric polynomial in exp(d_i t)
        if k==0:return {():C(m,size)}
        if not size:return {}
        out=defaultdict(int)
        for r in range(1,size+1):
            for j in range(k+1):
                if j==1:continue
                a=(-1)**(r-1)*C(k,j)*r**j
                for key,v in subset(size-r,k-j).items():add(out,key,v*a,j)
        for p,v in out.items():
            assert v%size==0
            out[p]=v//size
        return out


    def combine(poly):
        out=defaultdict(int)
        for j,c in enumerate(poly):
            if c:
                for key,v in subset(16,j).items():out[key]+=v*c
        return out


    def marked(g,k):
        output=defaultdict(int)
        for j,x in enumerate(g):
            if not x:continue
            for a in range(1,17):
                for b in range(1,17-a) if k==2 else (0,):
                    sign=(-1)**(a+b-k)
                    for i in range(j+1):
                        base=sign*x*C(j,i)*a**i
                        for l in range(j-i+1) if k==2 else (0,):
                            val=base*C(j-i,l)*b**l
                            for key,u in subset(16-a-b,j-i-l).items():
                                output[key,i,l]+=val*u
        return {abc:x for abc,x in output.items() if x}


    def norm(h,k):
        out=defaultdict(int)
        for (p,i,j),v in h.items():
            for (q,r,s),u in h.items():
                if k==0:add(out,p+q,v*u)
                if k==1:add(out,p+q,v*u,i+r)
                if k==2:
                    add(out,p+q,v*u,i+r,j+s)
                    add(out,p+q,-v*u,i+r+j+s)
        return out


    def energy(poly):
        return norm({(p,0,0):v for p,v in combine(poly).items() if v},0)


    def squares(poly):
        t=[0]*(2*len(poly)-1)
        for i,v in enumerate(poly):
            for j,u in enumerate(poly):t[i+j]+=u*v
        return combine(t)
    f2=squares(g)
    h2=squares(h)
    s2=squares(f)
    u=energy([0]+g)
    e=energy(g)
    v=norm(marked(g,1),1)
    w=norm(marked(g,2),2)
    q=energy([0]+f)
    r=energy(h)
    k=norm(marked(h,1),1)
    D=Z*DEN**2
    main={}
    tilted={}
    for p in set().union(f2,h2,s2,u,e,v,w,q,r,k):
        A=R(e.get(p,0),Z)
        B=(v.get(p,0)-16*C(m-1,15)*A)/C(m-2,15)
        H=(R(w.get(p,0),2)-120*C(m-2,14)*A-15*C(m-3,14)*B)/C(m-4,14)
        J=f2.get(p,0)-A-B-H
        main[p]=(R(u.get(p,0)*m*(m-1),16*(m-16)*Z)-50*A-H/b-J/c)/D
        T=R(r.get(p,0),Z)
        R1=(k.get(p,0)-16*C(m-1,15)*T)/C(m-2,15)
        tilted[p]=(T+R(q.get(p,0)*m*(m-1),16*(m-16)*Z)-64*R1-h2.get(p,0)-s2.get(p,0))/D
    raw=lambda p:{t:R(x,Z*DEN) for t,x in combine(p).items()}
    clean=lambda p:{t:x for t,x in p.items() if x}
    return tuple(map(clean,(main,raw(h),raw([0]+f),tilted)))

@cache
def signs(m,r,s,k):
    def fourth(l):
        N=16
        def moment(i):
            lo=max(0,N-(m-l))
            return R(sum(C(l,j)*C(m-l,N-j)*(m*j-N*l)**i for j in range(lo,min(N,l)+1)),C(m,N))
        return R(l*(m-l)**4+(m-l)*l**4,(m*l*(m-l))**2),moment(4)/moment(2)**2
    x0,y0=fourth(1)
    x1,y1=fourth(m//2)
    slope=(y0-y1)/(x0-x1)
    assert slope<0 and y0+slope*(R(1,m)-x0)<R(43,25)**2
    s,k=[R(int(v.numerator),int(v.denominator)) for v in (s,k)]
    minus=k-R(273 if m==33 else 268,10000)
    plus=2*k-minus
    assert 0<minus<plus and k<1
    p=q=h=R(1)
    charges=[]
    for j in range(16-r):
        p*=R(r-j,m-r-j)
        q*=R(16-r-j,m-16+r-j)
        h*=R(m-16-j,16-j)
        assert minus*plus>p*q
        charges.append(h*(p*plus+q*minus+(2 if j else -2)*p*q)/(minus*plus-p*q))
    B=max(charges)
    T=3*s/(2-s)
    assert 1<T<3
    # Complete the square by evaluating at its critical point.
    def high(z):
        a=(T-z)/2
        t=(plus-minus)*a/(2*(1+k))
        return k+a*a-z-t*t-(minus*(a+t)**2+plus*(a-t)**2)/2
    assert B==charges[0]
    tail=max(charges[2:])
    p=R(1067 if m==33 else 1070,1000*m)
    common=max(B-(B-charges[1])/(p*(m-2)),B-(B-tail)/(p*(2*m-6)))
    lam=B-common
    assert common>0 and lam>0
    def upper(l,h):
        shifted=h+R(113 if m==33 else 129,100000)
        return common*(1-l*l)+lam*(10000*shifted**2/(3203 if m==33 else 3215)+h*h/50)
    for j in range(4096):
        u=k+(1-k)*j/4096
        v=u+(1-k)/4096
        if high(u)>=0:
            assert high(u)*upper(u,v)<(T-v)**2*(1-v)**2/2
    return True



from math import isqrt
def phases(m):
    k,f,loss,eps,bound,edge=(3200,1067,3203,113,3221,2872) if m==33 else (3077,1070,3215,129,2970,2911)
    K,C0,L,V=R(k,10000),R(f,1000),R(loss,10000),R(bound,10000)
    var=R(16*(m-16),m*(m-1))
    assert edge**2*m>16*(m-16)*10**6
    assert (10*k+eps)**2<100*loss*bound
    assert (m-16)**2*L/m**2<var*R(31,50)**2
    e=approx(U[m],R(171,100),R(edge,1000),1)
    assert e<R(eps,100000)
    print('Taylor',m,int(10**10*e)+1)
    for i,((t,F,H),(a,b,d)) in enumerate(zip(mixes,prices[m],strict=True)):
        assert max(approx(F,R(t,100),R(3),1),approx(H,R(t,100),R(3),0))<R(1,100000)
        W=expression(m,F,H)
        H0=R(1+isqrt(int(var*b*b*10**14)),10**12)
        counts=[]
        for j,(p,c) in enumerate(zip(W,(L,R(a,100000),H0,-R(d,100000)))):
            if not j:
                if i:continue
                for v in p:
                    for q in v:p[v]*=R(31,50)**(q-2)
            p[()]+=R(597,2000)-c
            counts.append(positive(p))
        print('Newton',m,t,*map(len,W),sum(counts))
    h0,h1,h2,j,k0=(24621,24876,24401,75,65) if m==33 else (25941,26234,25711,85,67)
    count=[0]*7
    for i in range(k*4):
        a=R(i,40000)
        b=a+R(1,40000)
        G=b*b+(15*(m-16)-min(R(h0,100),R(h1,100)-j*b*b,R(h2,100)+k0*a*a))/m
        r=1-R(51,50)*b*b-V-C0*G
        if r>=V:count[0]+=1;continue
        if 25*r>=86*(K-a):count[1]+=1;continue
        assert r>0
        w=(1-a*a-r+R(64*m,m-2)*G)/65
        for h,(s,j0,q) in reversed(list(enumerate(prices[m]))):
            err=q*100000*w
            gap=100000*K+2-s*a
            z=j0*j0*r-gap*gap-err
            if z>0 and gap>0 and z*z>4*gap*gap*err:
                count[h+2]+=1
                break
        else:raise AssertionError((m,i))
    print('uniform',m,count)

if __name__=='__main__':
    for m in (33,34):phases(m)
