"""Newton moments, translated Taylor bounds and endpoint comparison."""
from functools import cache
from math import comb as C
from collections import defaultdict
from fractions import Fraction as R
from replaypowerkernel32 import positive,DEN
from replayharmonicphase70 import approx
U=[0,16199727604052,0,-7083899717128,0,927458180028,0,-57068508655,0,1909555095,0,-30335355]

def expression(g=U):
    m=42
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


    t=[0]*(len(g)*2-1)
    for i,x in enumerate(g):
        for j,y in enumerate(g):t[i+j]+=x*y
    f2=combine(t)
    u=energy([0]+g)
    e=energy(g)
    v=norm(marked(g,1),1)
    w=norm(marked(g,2),2)
    out={}
    for p in set(f2)|set(e)|set(u)|set(v)|set(w):
        A=R(e.get(p,0),Z)
        B=(v.get(p,0)-16*C(m-1,15)*A)/C(m-2,15)
        H=(R(w.get(p,0),2)-120*C(m-2,14)*A-15*C(m-3,14)*B)/C(m-4,14)
        J=f2.get(p,0)-A-B-H
        val=R(u.get(p,0)*m*(m-1),16*(m-16)*Z)-R(100,13)*A-R(35,3)*H-R(350,391)*J
        if val:out[p]=val/(Z*DEN**2)
    return out

def phases():
    m=42
    p=expression()
    test={a:v*R(71,100)**(sum(a)-2*len(a)) for a,v in p.items()}
    test[()]+=R(597,2000)-R(31086,100000)
    assert positive(test)==135751
    e=approx(U,R(162,100),R(3150,1000),1)
    assert e<R(76,1000000)
    assert 16*26*10**6<42*3150**2
    assert R(31086,100000)*R(52,42)**2<4*R(16*26,42*41)*R(71,100)**2

    print('Newton',len(p),135751,int(10**10*e)+1)
    initial()
    middle()
    gain()

def initial():
    k=R(4,17)
    short=R(13,21)
    for case,D in [(0,k),(1,R(1,2))]:
        k=R(27,125) if case else R(4,17)
        p=h=R(1);B=[]
        for i in range(8):
            p*=R(8-i,34-i)
            h*=R(26-i,16-i)
            assert D>=p and (D>p or i==0)
            B.append(h/2 if i==0 and p==D else p*h*(D+(-p if i==0 else p))/(D**2-p**2))
        a=max(B[0]-(B[0]-v)*R(350,380 if i==1 else 741) for i,v in enumerate(B) if i)
        assert B[0]>a>0
        lo,hi=(-k,k) if case else (k,R(1))
        for x in [short] if not case else [short,R(233,500)]:
            worst=R(-1)
            for j in range(8192):
                l=lo+(hi-lo)*j/8192
                r=lo+(hi-lo)*(j+1)/8192
                if case:
                    # 2x+c y>0 at c=M/(x(1-y)) for either sign of y.
                    assert 2*x*x>k*B[0]
                radius=max(l*l,r*r)
                small=0 if l<=0<=r else min(l*l,r*r)
                test=((k if case else r)+R(19,250000))**2/R(15543,50000)
                M=a*(1-small)+(B[0]-a)*(test+R(13,100)*radius)
                if case:assert M<B[0]
                q=D+(1-D)*x*x-l
                if q<0:continue
                worst=max(worst,q*M-x*x*(1-r)**2)
            print('endpoint',case,x,float(worst))
            assert worst<0


def middle():
    from math import factorial as f,isqrt
    def ceilroot(x):
        return R(isqrt(int(x*2**120))+1,2**60)
    # Reconstruct primitive transition coefficients using undivided lifts.
    def metric(m,q):
        return f(q)*f(m)//f(m-q)
    V=[[0]*9 for _ in range(10)]
    for j in range(1,9):
        m=42-2*j
        t=R(C(42,8)**2,C(42,16)*C(16,8)**2*metric(40,7)*metric(m,8-j))
        V[j+1][j]=ceilroot(t*metric(m-2,15-j)*R((j+1)*(42-j),42))
        V[j][j]=ceilroot(t*metric(m,16-j)*R(4*j*(42-j),42*m*m))
        V[j-1][j]=ceilroot(t*metric(m+2,17-j)*R(j*(43-j),42*(m+1)**2*(m+2)**2))
    a=[68063708,70261379,20578510,2678635,141943,2790,14]
    b=[85736609,49922134,12459226,1333574,60855,908]
    def apply(M,v):return [sum(x*y for x,y in zip(r,v)) for r in M]
    tail=[v[3:] for v in V[3:]]
    for x,y in zip(apply(zip(*tail),apply(tail,b)),b):assert 625*x<196*y
    for i in (1,2,3):
        for j in (1,2):
            if i+j>2:assert V[i][j]*1000<[[0,203],[569,538],[0,437]][i-1][j-1] or V[i][j]==0
    assert V[2][3]*1000<145
    p=h=R(1)
    c=[];q=[]
    for j in range(8):
        p*=R(8-j,34-j);h*=R(26-j,16-j)
        c.append(ceilroot(p*h));q.append(p)
    assert max(c[2:])==c[2] and max(q[2:])==q[2]
    # Entrywise upper table for unscaled rows. One application to a
    # strictly positive vector bounds the entire quadratic form.
    w=[391,838,56,378]
    t=[[c[0],0,0,0],[0,0,R(569,1000),0],[0,0,R(269,500),R(437,1000)],
       [R(203,1000),R(269,500),0,R(437,1000)],[0,R(29,200),R(29,200),R(14,25)]]
    for i in range(2160,2353):
        l=R(i,10000);r=min(q[0],l+R(1,10000))
        z=[1/(l+x) for x in (1,q[0],-q[1],q[1],-q[2])]
        m,n,o,p=[x*x*y for x,y in zip((c[0],c[1],c[1],c[2]),z[1:])]
        price=(m-n)*R(35,38)
        base=m-price
        assert price>0 and base>max(o,p+price*R(391,350))
        assert base*(1-l*l)+price*((r+R(19,250000))**2/R(15543,50000)+R(13,100)*r*r)<1-r
        v0=[c[0]*z[1]*t[1][2]+c[1]*z[3]*t[3][0],c[1]*(z[2]*t[2][2]+z[3]*t[3][1]),0,c[1]*z[3]*t[3][3]]
        v1=[0,c[1]*z[2]*t[2][3]+c[2]*z[4]*t[4][1],c[2]*z[4]*t[4][2],c[2]*z[4]*t[4][3]]
        mat=t+[v0,v1]
        scale=z+[1/(base-o),1/(base-p-price*R(391,350))]
        v=apply(zip(*mat),[x*y for x,y in zip(apply(mat,w),scale)])
        assert all((1-l*l)*(q[0]-l)*x<(1-R(1689,1000)*r)**2*y for x,y in zip(v,w))
    print("positive-vector cells",193)

def gain():
    m=42
    def fourth(l):
        N=16
        def moment(i):
            lo=max(0,N-(m-l))
            return R(sum(C(l,j)*C(m-l,N-j)*(m*j-N*l)**i for j in range(lo,min(N,l)+1)),C(m,N))
        return R(l*(m-l)**4+(m-l)*l**4,(m*l*(m-l))**2),moment(4)/moment(2)**2
    x0,y0=fourth(1)
    x1,y1=fourth(m//2)
    slope=(y0-y1)/(x0-x1)
    assert slope<0 and y0+slope*(R(1,m)-x0)<R(2942,1000)

    from math import isqrt
    def up(x):
        return R(isqrt(int(2**110*x))+1,2**55)
    k=R(27,125)
    v=R(216076,10**6)**2/R(15543,50000)
    t=R(24,100);g=R(2942,1000)
    b=t*(1-g*t*t/6)
    q=t**4*g/4-(t**2/2-t**4*g/24)**2
    # Bound the admissible imaginary component by the larger quadratic root.
    for i in range(6144):
        l,r=k*i/6144,k*(i+1)/6144
        H=k-l*(1-t*t/2)
        u=(b*H+up(q*((b*b+q)*(1-l*l)-H*H)))/(b*b+q)
        U=390+42*(r*r-(1-R(113,100)*r*r-v-min(v,u*u))*R(50,57))
        assert U<R(18329,50)
    print('gain replay',6144)

if __name__=='__main__':phases()
