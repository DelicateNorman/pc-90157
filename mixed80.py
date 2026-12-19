from math import comb,factorial,lcm,floor
from itertools import permutations
from collections import defaultdict
from fractions import Fraction as F
from phasecoeff80 import initial, polys,table
import shortpower32 as p
m=40;N=16
V=F(16,65)
def mean(f):return {k:x for (k,i,j),x in p.moments(f,0,m).items()}
def sq(f,i):return p.square(p.moments(f,i,m),i,m)
def calc(f):
    u=sq([0]+f,0)
    total=mean(p.mul(f,f))
    a,b,c=[sq(f,i) for i in range(3)]
    e1=p.mix((1/V,b),(-N*N/(m*V),a))
    k=F(comb(m-4,N-2),comb(m,N))
    e2=p.mix((1/k,c),(-F(comb(N,2)**2,comb(m,2))/k,a),(-(N-1)**2*V/(m-2)/k,e1))
    e3=p.mix((1,total),(-1,a),(-1,e1),(-1,e2))
    return [p.mix((1/V,u)),a,e1,e2,e3]
def certificate(poly):
    # Symmetrize across four iid draws. Absorb all longer products.
    f=defaultdict(F)
    for p,y in poly.items():
        if len(p)>4:
            f[(0,0,0,0)]-=abs(y)
            continue
        entries=set(permutations([j-2 for j in p]+[0]*(4-len(p))))
        for k in entries:f[k]+=y/len(entries)
    scale=lcm(*(v.denominator for v in f.values()))
    f={t:int(v*scale) for t,v in f.items() if v}
    assert max(max(t) for t in f)<=22
    size=lcm(*(comb(22,i) for i in range(23)))
    T=[[(-1 if j<0 and i%2 else 1)*comb(abs(j),i)*(size//comb(22,i))
        for i in range(23)] for j in range(-22,23)]
    # Repeatedly convert the first variable. By symmetry, use sorted nodes.
    def step(row,start):
        if len(next(iter(row)))==1:
            return min(sum(v*T[j][i] for (i,),v in row.items()) for j in range(start,45)),45-start
        best=None
        count=0
        for j in range(start,45):
            part=defaultdict(int)
            for indices,value in row.items():
                part[indices[1:]]+=value*T[j][indices[0]]
            low,n=step(part,j)
            count+=n
            if best is None or low<best:best=low
        return best,count
    val,n=step(f,0)
    assert n==comb(48,4)
    low=F(val,scale*size**4)
    assert low>0
    return n,floor(10**9*low)

def proof(W,r):
    return certificate({k:y*r**(sum(k)-2*len(k)) for k,y in W.items()})
def error(f,e,t,s=0,w=0,odd=1):
    n=34;d=F(31,10)
    assert all(i%2==odd or x==0 for i,x in enumerate(f))
    z=[(-1)**(k//2)*(t**k+w*s**k)/factorial(k) if k%2==odd else F(0) for k in range(n+1)]
    for i,x in enumerate(f):z[i]-=x
    a=((d*t)**(n+1)+abs(w)*(d*s)**(n+1))/factorial(n+1)
    b=d/48
    worst=0
    for j in range(48):
        y=j*b
        h=[sum(z[k]*comb(k,i)*y**(k-i) for k in range(i,n+1))*b**i/comb(n,i) for i in range(n+1)]
        for l in range(n+1):
            worst=max(worst,abs(sum(comb(l,i)*h[i] for i in range(l+1)))+a)
    assert worst<e,(float(worst),float(e))
    return int(worst*10**10)+1
def check():
    K=F(2141,10000);U=F(33496,100)
    assert F(16*24,40)<F(31,10)**2
    a,b,c,d=[F(comb(16,i),comb(40,i)) for i in range(1,5)]
    slope=a-7*b+12*c-6*d
    assert slope<0 and 3*(b-2*c+d)+slope/40<F(2945,1000)*V**2
    R0=[F(z,10**15) for z in initial]
    error(R0,F(75,1000000),F(164,100))
    p.C=F(112,100);p.A=F(13,100)
    x=p.expand(R0,m)
    x[()]-=F(3159,10000)
    print('small',proof(x,F(7,10)),flush=True)
    assert F(3159,10000)*F(6,5)**2<4*V*F(49,100)
    assert 360+40*(F(1,400)-(1-F(113,40000)-2*F(214175,1000000)**2/F(3159,10000))/F(112,100))<U
    end=F(1,20)
    for row,arr in zip(table,polys):
        l,h,r,C,A,t,b,d,w,e,j,g=[F(x,1000) for x in row[:12]]
        l/=10;h/=10
        L=F(row[12],10000)
        dx,dy,dz=[F(x,1000000) for x in row[13:]]
        R,P,Q=[[F(z,10**15) for z in a]for a in arr]
        assert l==end<h<=K
        end=h
        print('err',error(R,dx,t),error(P,dy,b,d,w),error(Q,dz,b,d,-w,0),flush=True)
        H=C*38/40-1;J=C*74/40-1
        assert min(g,e,j,H-e,J-j,A,C)>0
        X=calc(R)
        x=p.mix((1,X[0]),(-1/A,X[1]),(-(1+g)/(H-e),X[3]),(-(1+g)/(J-j),X[4]),(-L,{():1}))
        assert L*F(6,5)**2<4*V*F(49,100)
        print('real',l,proof(x,F(7,10)),flush=True)
        vx=(K+dx)**2/L
        Y=calc(P);Z=calc(Q)
        D=p.mix((1,Y[0]),(-1/H,Y[3]),(-1/J,Y[4]),(-1/g,Z[2]),(-1/e,Z[3]),(-1/j,Z[4]))
        # Taylor bound gives a positive signed first projection.
        assert V*(b+w*d)-(b**3+w*d**3)*F(2945,6000)*V**2>dy
        B=K*(1+w)+dy+dz
        for u in [l,h]:
            T=1-u*u-(1+g)*(vx+A*u*u)-C*(u*u+(360-U)/40)
            assert T>0 and 4*V*r*r*T>K*K-u*u
            W=p.mix((T,D),(-B*B,{():1}),(2*B*u,mean(Q)),(-u*u,Z[1]))
            print('phase',u,len(W),proof(W,r),flush=True)
    assert end==K
if __name__=='__main__':check()
