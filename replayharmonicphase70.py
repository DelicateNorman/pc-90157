"""Independent Newton recursion and rational substitutions for the phase tests at 35 pairs."""
from collections import defaultdict
from fractions import Fraction as R
from functools import cache
from math import comb as C
from replaypowerkernel32 import DEN,positive
from math import factorial
U,V,W,V2,W2,V3,W3,V4,W4=[[0,17143937983831,0,-8371997637205,0,1203504772910,0,-75550935191,0,1949004531],[0,7599998701312,0,-731619446821,0,21122937551,0,-288559678,0,2070111],[9999981488726,0,-2887897076349,0,138917190246,0,-2647535515,0,23864404,0],[0,5999999900487,0,-359999446916,0,6479507283,0,-55388818,0,257940],[9999998192845,0,-1799989955240,0,53991047921,0,-645198765,0,3805401,0],[0,6999999467726,0,-571663707886,0,14003195356,0,-162575198,0,1005559],[9999991743432,0,-2449954098813,0,100000719150,0,-1621173530,0,12638216,0],[0,4999999986392,0,-208333257713,0,2604099345,0,-15479977,0,51134],[9999999702594,0,-1249998347173,0,26040194827,0,-216554150,0,909911,0]]


def expression(g=U,f=V,h=W):
    m=35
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
        main[p]=(R(u.get(p,0)*595,152*Z)-25*A-H*R(35000,541)-J*R(4375,4241))/D
        T=R(r.get(p,0),Z)
        R1=(k.get(p,0)-16*C(m-1,15)*T)/C(m-2,15)
        tilted[p]=(T+R(q.get(p,0)*595,152*Z)-44*R1-h2.get(p,0)-s2.get(p,0))/D
    raw=lambda p:{t:R(x,Z*DEN) for t,x in combine(p).items()}
    clean=lambda p:{t:x for t,x in p.items() if x}
    return tuple(map(clean,(main,raw(h),raw([0]+f),tilted)))

def approx(poly,t,d,sn):
    # Full degree 30 and 256 translated intervals, exact input data.
    h=d/512
    z=[(-1)**(j//2)*t**j/factorial(j) if j%2==sn else R(0) for j in range(31)]
    for j,x in enumerate(poly):z[j]-=R(x,DEN)
    worst=R(0)
    for b in range(1,512,2):
        a=b*h
        w=sum(abs(sum(z[j]*C(j,k)*a**(j-k) for j in range(k,31)))*h**k for k in range(31))
        worst=max(worst,w)
    return worst+(d*t)**31/factorial(31)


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
    minus=k-R(131,5000)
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
    assert m==35 and B==charges[0]
    def cost(y):return (y+R(151,100000))**2/R(16089,50000)
    tail=max(charges[2:])
    lam=(charges[0]-tail)*R(4375,8616)
    common=B-lam
    assert lam>0 and common>0
    assert common>=charges[1]+R(541,35000)*lam
    assert tail+R(4241,4375)*lam==common
    def upper(l,h):return common*(1-l*l)+lam*(cost(h)+h*h/25)
    for j in range(4096):
        u=k+(1-k)*j/4096
        v=u+(1-k)/4096
        if high(u)>=0:
            assert high(u)*upper(u,v)<(T-v)**2*(1-v)**2/2
    return True


def check():
    assert R(304,35)<R(737,250)**2 and (R(2963,10000)+R(151,100000))**2<R(2757,10000)*R(16089,50000)
    assert signs(35,7,R(14217637,20000000),R(2963,10000))
    a=approx(U,R(343,200),R(737,250),1)
    assert a<R(151,100000)
    print('Schur checked and error',int(a*10**10)+1)
    for t,f,h,low,g,r in [(76,V,W,92700,35678,970),(60,V2,W2,95430,28960,391),(70,V3,W3,93800,33231,709),(50,V4,W4,96820,24470,192)]:
        errs=[approx(z,R(t,100),R(3),i) for z,i in [(f,1),(h,0)]]
        assert max(errs)<R(1,100000)
        u=expression(U,f,h)
        d=R({76:18033185,60:14638305,70:16796555,50:12371337}[t],10**8)
        assert d*d*595>152*R(g,100000)**2
        for poly,v in zip(u,[R(16089,50000),R(low,100000),d,-R(r,100000)],strict=True):
            s=poly.copy()
            s[()]+=R(597,2000)-v
            assert positive(s)==135751
        print('Newton',t,*[int(e*10**10)+1 for e in errs],*map(len,u))

Q=R

def accepts(l,h,u):
    z=h*h
    g=(285-u)/35+z
    b=Q(2757,10000)
    c=1-b-Q(26,25)*z-Q(1077,1000)*g
    if c>b or 25*c>86*(Q(2963,10000)-l):return 0
    if c<=0:return -1
    w=(1-l*l-c+Q(1540,33)*g)/45
    assert w>0
    for i,(a,q,e) in enumerate([(9682,24470,192),(9380,33231,709),(9543,28960,391),(9270,35678,970)]):
        y=29632-a*10*l
        x=q*q*c
        t=100000*e*w
        assert y>0
        if x>t+y*y and (x-t-y*y)**2>4*y*y*t:return i+1
    return -1
def cover():
    # Scan closed amplitude cells directly with a uniform mesh.
    stats=[0]*5
    for j in range(2963):
        l,h=Q(j,10000),Q(j+1,10000)
        bound=min(Q(541,2)+68*l*l,Q(5457,20),Q(6899,25)-90*h*h,max(Q(6783,25),Q(27707,100)-120*h*h))
        i=accepts(l,h,bound)
        assert i>=0,j
        stats[i]+=1
    return stats
def phases():
    check()
    print('amplitude grid',cover())
