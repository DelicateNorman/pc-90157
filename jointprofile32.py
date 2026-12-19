from nested32 import Q,K,N,C,cache
from outerbound32 import up,direction
from math import ceil
S=10**10
gap=Q(5537,10000)

@cache
def dual(b,i,j,k):
    assert min(i,j)>=0 and 1<=b<=11
    n=45-b
    p,q,t=[Q(v,10**6) for v in (i,j,k)]
    def val(w):
        h=16-(w+1)//2
        A=h*(n+1-h-w%2)
        c=p*(w in (0,2,2*b))+q*(w in (0,2*b-2,2*b))
        return A-min(n,c*C(n,h)/N)-t*w
    return max(map(val,range(2*b+1)))+(p+q)*K**2+t*Q(32*b,45),2*t*t*b*n/45

def lines(d,g,data,mixed):
    T=[0]
    for j in range(1,45):
        z=Q(16,45)+up(g*j*(45-j)/90)/j
        f=direction(45,d,z) if z<=Q(13,25) else Q(121,500)/(d-1)
        T.append(int(S*up(f))*j)
    T.append(int(S*up((480-45*(1+gap-K*K))/d)))
    for row in data:
        b=row[0]
        z,c=dual(*row)
        T[45-b]=min(T[45-b],int(S*up((z+up(g*c))/d)))
    for i in range(44,0,-1):T[i]=min(T[i],T[i+1])
    info=[]
    for c,i,p,r,a,b,z,w,price in mixed:
        E=Q(5*z*z+c*w*w+2*c*z*w,10**8)-Q((5*z+c*w)**2,45*10**8)
        h=up((Q(price,10**6)+up(2*g*E))/d)
        info.append((45-c,i,int(S*h)))
    return T,info

def small(T,den=1):
    blocks=[]
    for a,b in zip(T,T[1:]):
        v,n=b-a,1
        while blocks and blocks[-1][0]*n<blocks[-1][1]*v:
            w,l=blocks.pop()
            v+=w;n+=l
        blocks.append((v,n))
    assert blocks[-1][0]>=0
    return sum((v*v+n-1)//n for v,n in blocks)<(den*S)**2

def cell(T,info,a,b):
    # a <= S_40 <= b, in units 1/S
    U=T.copy()
    U[40]=b
    for j,i,H in info:
        U[j]=min(U[j],(20*H-(20-i)*a+i-1)//i)
    for j in range(44,0,-1):U[j]=min(U[j],U[j+1])
    if U[40]<a:return True
    if small(U):return True
    # V_j(x)=min(U_j,b+(j-40)x); change at one rational knot for each j.
    for j,u in enumerate(U):
        if j==40:p,q=0,1
        elif j<40:p,q=b-u,40-j
        else:p,q=u-b,j-40
        if p<0 or p*40>b*q:continue
        B=[min(y*q,b*q+(i-40)*p) for i,y in enumerate(U)]
        if not small(B,q):return False
    return True

def test(d,g,data,mixed):
    T,info=lines(d,g,data,mixed)
    count=0
    todo=[(0,T[40])]
    while todo:
        a,b=todo.pop()
        if cell(T,info,a,b):
            count+=1
        else:
            assert b-a>5,(a,b)
            c=(a+b)//2
            todo.extend([(a,c),(c,b)])
    return count
