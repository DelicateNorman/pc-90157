"""Independent degree-five replay by integer evaluation on each box."""
from fractions import Fraction as Q
from collections import Counter
from math import comb,lcm

def inverse(n=5):
    A=[[Q(comb(n,k)*j**k*(n-j)**(n-k),n**n) for k in range(n+1)]
        +[int(k==j) for k in range(n+1)] for j in range(n+1)]
    for i in range(n+1):
        A[i]=[Q(v,A[i][i]) for v in A[i]]
        for j in range(n+1):
            if i!=j:A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    M=[r[n+1:] for r in A]
    d=lcm(*(v.denominator for row in M for v in row))
    return [[int(d*v) for v in row] for row in M]

I=inverse()
def parameters(b,lo,hi):
    c=10-b
    beta0=Q((b+1)*(12-b),12)
    gamma0=Q((c+1)*(12-c),12)
    f=lo*beta0*gamma0*Q(6,11)
    total=(hi*(beta0+gamma0)-Q(1,3))/(hi+Q(3,2))
    if b==3:
        l1=Q(1)
        l2=min(Q(169,20)/f,total-1)
        alpha,beta,rho=Q(4,5),Q(1,5),Q(1,3)
    else:
        l1=min(Q(169,20)/f,total-Q(98,11)*lo/(f*hi))
        l2=min(Q(980441,93150)/f,total-Q(84,11)*lo/(f*hi))
        alpha,beta,rho=Q(3,2),Q(1,4),Q(1,2)
    # Recover the S coefficients by eliminating T3.
    Y=comb(2*b,2)
    Z=comb(4+2*b,2)
    n=comb(2*b-3,2)
    j=comb(2*b-2,2)-n
    ell=comb(2*b-1,2)-n
    q=(2*alpha+(ell-j)/f)/3
    H=(2*alpha-j/f)*(f-1)+2*beta*Y-beta**2*Z-(Y-n)/f-n
    return f,l1,l2,min(total,l1+l2),alpha**2,2*alpha*beta,q,(H-Q(1,10))/12,rho

def cover(b,lo,hi):
    params=parameters(b,lo,hi)
    cut=(params[6]-params[5])/params[4]
    assert 0<cut<1
    den=lcm(*(p.denominator for p in params))
    counts=Counter()

    def visit(left,right,bottom,top,depth,low):
        # All coordinates and parameters are integers divided by e.
        e=lcm(den,5*left.denominator,5*right.denominator,
              5*bottom.denominator,5*top.denominator)
        f,l1,l2,total,slope,offset,q,K,rho=[int(e*p) for p in params]
        x0,x1,t0,t1=[int(e*p) for p in (left,right,bottom,top)]
        def values(x,t):
            a=e+x-t
            M=e*t+total*a
            d=e*(t-e)+l2*a
            p=slope*x+offset*e
            r=f*x
            J=t*(p-q*e)
            L=K*(e-t)*e**2-t*q*d
            outside=(a,11*t-2*x,M*M-4*r*e**2)
            if low:
                assert J<=0
                D=L*e-J*d
                G=(e*e+l1*a)*L-J*r*e
                return outside+(D,G,G-rho*a*e**4,G+2*D*e)
            assert J>=0
            return outside+(2*L*e-J*M,(L**2+J**2*r)*e-L*J*M)
        grid=[values(x,t) for x in range(x0,x1+1,(x1-x0)//5)
              for t in range(t0,t1+1,(t1-t0)//5)]
        assert len(grid)==36
        for idx,v in enumerate(zip(*grid)):
            if idx<3 and max(v)>=0:continue
            if idx>=3 and min(v)<0:
                if low:continue
                break
            tmp=[[sum(h*k for h,k in zip(v[i:i+6],row)) for row in I] for i in range(0,36,6)]
            vals=[sum(u*w for u,w in zip(line,col)) for line in I for col in zip(*tmp)]
            if idx<3:
                if max(vals)<0:
                    counts['outside']+=1
                    return
            elif min(vals)>=0:
                if low or idx==4:
                    counts['proved']+=1
                    return
            elif not low:break
        if depth>=26:raise ArithmeticError("undecided box")
        if depth%2==0:
            m=(left+right)/2
            visit(left,m,bottom,top,depth+1,low)
            visit(m,right,bottom,top,depth+1,low)
        else:
            m=(bottom+top)/2
            visit(left,right,bottom,m,depth+1,low)
            visit(left,right,m,top,depth+1,low)
    visit(Q(0),cut,Q(0),Q(2),0,True)
    visit(cut,Q(1),Q(0),Q(2),0,False)
    return counts

if __name__=="__main__":
    for b in (3,4):
        ends=([0,4,8,14,20] if b==3 else
              list(range(0,10,2))+list(range(10,19))+[26])
        r=[1+Q(i,200) for i in ends]
        vs=[cover(b,l,h) for l,h in zip(r,r[1:])]
        print("b",b,"by band",[sum(x.values()) for x in vs])
        print(sum(vs,Counter()))
