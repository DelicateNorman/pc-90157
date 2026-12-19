"""Newton moments, translated Taylor bounds and endpoint comparison."""
from functools import cache
from math import comb as C
from collections import defaultdict
from fractions import Fraction as R
from replaypowerkernel32 import positive,DEN
from replayharmonicphase70 import approx
U=[0,16399711615097,0,-7349441735522,0,986066432847,0,-62162799863,0,2129350400,0,-34574851]

def expression(g=U):
    m=41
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
        val=R(u.get(p,0)*m*(m-1),16*(m-16)*Z)-R(100,13)*A-R(2050,173)*H-R(2050,2282)*J
        if val:out[p]=val/(Z*DEN**2)
    return out

def phases():
    m=41
    p=expression()
    test={a:v*R(7,10)**(sum(a)-2*len(a)) for a,v in p.items()}
    test[()]+=R(597,2000)-R(1601,5000)
    assert positive(test)==135751
    e=approx(U,R(164,100),R(3124,1000),1)
    assert e<R(9,100000)
    assert 16*25*10**6<41*3124**2
    assert R(1601,5000)*R(50,41)**2<4*R(16*25,41*40)*R(7,10)**2

    print('Newton',len(p),135751,int(10**10*e)+1)
    initial()
    middle()
    fourth()

def initial():
    k=R(8,33)
    short=R(25,41)
    for case,D in [(0,k),(1,R(51,100))]:
        k=R(27,125) if case else R(8,33)
        p=h=R(1);B=[]
        for i in range(8):
            p*=R(8-i,33-i)
            h*=R(25-i,16-i)
            assert D>=p and (D>p or i==0)
            B.append(h/2 if i==0 and p==D else p*h*(D+(-p if i==0 else p))/(D**2-p**2))
        a=max(B[0]-(B[0]-v)*R(2050,2223 if i==1 else 4332) for i,v in enumerate(B) if i)
        assert B[0]>a>0
        lo,hi=(-k,k) if case else (k,R(1))
        for x in [short] if not case else [short,R(23,50)]:
            worst=R(-1)
            for j in range(8192):
                l=lo+(hi-lo)*j/8192
                r=lo+(hi-lo)*(j+1)/8192
                if case:
                    # 2x+c y>0 at c=M/(x(1-y)) for either sign of y.
                    assert 2*x*x>k*B[0]
                radius=max(l*l,r*r)
                small=0 if l<=0<=r else min(l*l,r*r)
                test=((k if case else r)+R(9,100000))**2/R(1601,5000)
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
        m=41-2*j
        t=R(C(41,8)**2,C(41,16)*C(16,8)**2*metric(39,7)*metric(m,8-j))
        V[j+1][j]=ceilroot(t*metric(m-2,15-j)*R((j+1)*(41-j),41))
        V[j][j]=ceilroot(t*metric(m,16-j)*R(4*j*(41-j),41*m*m))
        V[j-1][j]=ceilroot(t*metric(m+2,17-j)*R(j*(42-j),41*(m+1)**2*(m+2)**2))
    b=[8575165636,4990783737,1241437516,131944656,5957638,87527]
    def apply(M,v):return [sum(x*y for x,y in zip(r,v)) for r in M]
    tail=[v[3:] for v in V[3:]]
    for x,y in zip(apply(zip(*tail),apply(tail,b)),b):assert 40000*x<12321*y
    for i in (1,2,3):
        for j in (1,2):
            if i+j>2:assert V[i][j]*1000<[[0,209],[564,542],[0,431]][i-1][j-1] or V[i][j]==0
    assert V[2][3]*1000<148
    p=h=R(1)
    c=[];q=[]
    for j in range(8):
        p*=R(8-j,33-j);h*=R(25-j,16-j)
        c.append(ceilroot(p*h));q.append(p)
    assert max(c[2:])==c[2] and max(q[2:])==q[2]
    def pd(G):
        while G:
            x=G[-1][-1]
            if x<=0:return False
            G=[[r[j]-r[-1]*G[-1][j]/x for j in range(len(G)-1)] for r in G[:-1]]
        return True
    E=[[0]*4 for _ in range(5)]
    for i,k in enumerate((0,1,1,2)):E[i+1][i]=c[k]
    F=[[R(x,1000) for x in row] for row in ((0,0,0,0),(0,0,564,0),(0,0,542,431),(209,542,0,431),(0,148,148,555))]
    F[0][0]=c[0]
    total=0
    for part in range(10):
        a=R(27,125)+(q[0]-R(27,125))*part/10
        b=R(27,125)+(q[0]-R(27,125))*(part+1)/10
        assert q[0]*2*R(1657,1000)<1 and R(1657,1000)>R(41*40,30*33)
        assert all(1+q[0]-2*u-R(1657,1000)*(2*q[0]-(q[0]+1)*u)>0 for u in (0,q[0]))
        factor=ceilroot((1-a)*(q[0]-a)/(1-R(1657,1000)*a)**2)
        d=[(1+a)/(a+t) for t in (1,q[0],-q[1],q[1],-q[2])]
        F0=[[factor*x for x in row] for row in F]
        area=((b+R(9,100000))**2/R(1601,5000)+R(13,100)*b*b)/(1-b*b)
        W=[x-area for x in [1,-R(173,2050),0,-R(2282,2050)]]
        for P,T in ((E,F0),(F0,E)):
            def endpoint(t,delta):
                M=[[u+v*t for u,v in zip(r,s)] for r,s in zip(P,T)]
                G=[[sum(w*r[i]*r[j] for w,r in zip(d,M)) for j in range(4)] for i in range(4)]
                for scale in (0,10,15,20,5,25,30,35,40):
                    H=[[-x for x in row] for row in G]
                    for i in range(4):H[i][i]+=1+t*t+R(scale,1000)*W[i]-delta
                    if pd(H):return True
                return False
            def visit(l,r):
                if all(endpoint(t,(r-l)**2/4) for t in (l,r)):return 1
                assert (r-l)>R(1,1024),(a,l)
                return visit(l,(l+r)/2)+visit((l+r)/2,r)
            total+=visit(R(0),R(1))
    print('endpoint intervals',total)
def fourth():
    m=41
    def fourth(l):
        N=16
        def moment(i):
            lo=max(0,N-(m-l))
            return R(sum(C(l,j)*C(m-l,N-j)*(m*j-N*l)**i for j in range(lo,min(N,l)+1)),C(m,N))
        return R(l*(m-l)**4+(m-l)*l**4,(m*l*(m-l))**2),moment(4)/moment(2)**2
    x0,y0=fourth(1)
    x1,y1=fourth(m//2)
    slope=(y0-y1)/(x0-x1)
    assert slope<0 and y0+slope*(R(1,m)-x0)<R(2945,1000)


if __name__=='__main__':phases()
