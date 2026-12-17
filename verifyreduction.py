"""Mixed Gram certificate and scalar signs for reduction24.md; use python3 -B."""
from fractions import Fraction as Q
from math import comb
from scalar import coef

F0=Q(84,11)
rows=[
    [[-65600,11700,470,11000,206100,-231650,56300],
     [-46600,8600,190,4200,131000,94000,37550]],
    [[-55550,10280,85,3800,183540,-170850,56050],
     [-40616,7682,47,1870,126990,48555,39130]]]

def moments(a,b,j):
    t=[]
    m=[]
    for i in range(6):
        t.append(sum((-1)**l*comb(a-j,l)*comb(b-j,l)*comb(j,i-l)
                     for l in range(i+1)))
        val=t[i]-sum(Q(comb(a-l,i-l)*comb(b-l,i-l),comb(24-2*l,i-l))*m[l]
                     for l in range(i))
        m.append(val)
    vol=comb(a+b,a) if j==0 else 0
    return t,m,vol

def columns():
    for a,b in [(6,6),(6,12),(12,12)]:
        for j in range(0,a+1,2 if a==b else 1):
            t,m,F=moments(a,b,j)
            x,y,z=[int((a,b)==k) for k in [(6,6),(6,12),(12,12)]]
            row=[x,y,z,(y+2*x)*m[1],(z-4*x)*m[1],(x-y)*F,x*(F-F0)]
            for k,d in [(2,Q(19,10)),(3,-7),(3,-6),(5,-24),(5,-25)]:
                row.append((x*d*d-2*y*d+z)*m[k])
            yield (a,b,j),row,(2*x-y)*t[2]
def mix():
    cols=list(columns())
    skip=[(6,12,1),(6,12,5),(12,12,0),(12,12,2),(12,12,4),(12,12,10)]
    A=[list(map(Q,w+[v])) for name,w,v in cols if name not in skip]
    assert len(A)==12
    for k in range(12):
        p=next(i for i in range(k,12) if A[i][k])
        A[p],A[k]=A[k],A[p]
        A[k]=[v/A[k][k] for v in A[k]]
        for i in range(12):
            if i!=k:
                A[i]=[a-A[i][k]*b for a,b in zip(A[i],A[k])]
    c=[a[-1] for a in A]
    assert sum(c[:3])>-Q(1,80) and c[6]>3 and min(c[7:])>0
    for name,w,v in cols:
        rem=v-sum(a*b for a,b in zip(c,w))
        assert rem>0 if name in skip else rem==0
    print("mixed: 12 pivots, 6 positive residuals",sum(c[:3]),c[6])
    print("dual",*c)

def verify(label,j):
    b,c,h,k,r,e,s=[Q(i,1000000) for i in rows[label][j-1]]
    U=h/k
    H=Q(63,8) if label else F0
    L=Q(31028417,3036000)/H if label else Q(6,5)
    M=Q(277,1000) if label and j==2 else Q(3,10)
    lo,hi=[Q(i,100000) for i in ((196074,196076) if label else (205640,205660))]
    cut=Q(6,5)
    assert 0<U<M<cut<lo<hi<Q(5,2) and (e<0)==(j==1)
    assert s>0 and Q(1,25)-c-h/2>0 and 1<L<2
    tests=[]
    def check(P,n,left,right):
        v=coef(P,n,Q(left),Q(right))
        if min(v)>0:
            tests.extend(v)
            return
        assert right-left>Q(1,100000)
        mid=(left+right)/2
        check(P,n,left,mid)
        check(P,n,mid,right)
    def AB(u,mode,above=False):
        w=k*u-h
        A=Q(1,25)-c+s*u
        B=(Q(2,5)+b)*u+(r+2*s)*u*u+e*above
        if mode==2:
            return A+w/(2-L), B+w*(1+2*u)*L/(2*(2-L))
        assert mode==3 and above
        return A+w, B+w*(Q(1,2)+Q(21,4)/u)
    check(lambda u:4*(Q(1,25)-c+s*u+(k*u-h)/2)-(Q(2,5)+b+(r+2*s)*u)**2,2,0,U)
    def G(u):
        A,B=AB(u,2)
        return 4*u*u*A-B*B
    check(G,4,U,M)
    for l,z,mode in [(M,cut,2),(cut,hi,2),(lo,Q(5,2),3)]:
        def end(u):
            A,B=AB(u,mode,l>=cut)
            D=1+5*L*u/(7-L) if mode==2 else 1+Q(35,8)/u
            scale=1 if mode==2 else u*u
            return scale*(u*u-A*D*D),scale*(u*u+A*D*D-B*D)
        for i in (0,1):check(lambda u:end(u)[i],mode+1,l,z)
    p0=Q(75,11)+Q(5,6)*(H-F0)
    gap=15*b+66*c+j*e+r*p0-(3+p0)/H+Q(9,25)+s*(3*(H-F0)-Q(1,80))
    slope=Q(80,63)*(r-1/H)+4/H-5*k-10*s
    assert min(gap,slope,r-1/H)>0
    print("H, case",H,j,"positive coefficients",len(tests),"gap",gap,"slope",slope)

if __name__=="__main__":
    mix()
    for k in (0,1):
        for j in (1,2):
            verify(k,j)
    for h,F,m,rhs in [(Q(11069,2000),Q(60,11),38,Q(63,8)),(Q(168,25),Q(70,11),41,Q(63,8)+Q(31028417,3036000))]:
        margin=h*(m*h-2*F)/(6*h+9*F)-rhs-(h if m==38 else 0)
        assert margin>0
        print("mixed threshold",h,margin)
