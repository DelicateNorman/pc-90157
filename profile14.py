from shortnest import Q,C,cache,params
from outerbound32 import up,direction
from math import ceil
S=10**10


@cache
def dual(m,b,i,j,k):
    N=C(m,16)
    K=Q(params[m][0],1000)
    assert min(i,j)>=0 and 1<=b<=11
    n=m-b
    p,q,t=[Q(v,10**6) for v in (i,j,k)]
    def val(w):
        h=16-(w+1)//2
        A=h*(n+1-h-w%2)
        c=p*(w in (0,2,2*b))+q*(w in (0,2*b-2,2*b))
        return A-min(n,c*C(n,h)/N)-t*w
    return max(map(val,range(2*b+1)))+(p+q)*K**2+t*Q(32*b,m),2*t*t*b*n/m

def lines(m,d,g,data,mixed):
    K,gap=[Q(t,1000) for t in params[m][:2]]
    T=[0]
    for j in range(1,m):
        z=Q(16,m)+up(g*j*(m-j)/(2*m))/j
        f=direction(m,d,z) if z<=Q(13,25) else Q(m-16,4*(m-15))/(d-1)
        T.append(int(S*up(f))*j)
    T.append(int(S*up((16*(m-15)-m*(1+gap-K*K))/d)))
    for row in data:
        if row[0]!=m:continue
        b=row[1]
        z,c=dual(*row)
        T[m-b]=min(T[m-b],int(S*up((z+up(g*c))/d)))
    for i in range(m-1,0,-1):T[i]=min(T[i],T[i+1])
    info=[]
    for M,B,c,i,p,r,a,b,z,w,price in mixed:
        if M!=m:continue
        E=Q(B*z*z+c*w*w+2*c*z*w,10**8)-Q((B*z+c*w)**2,m*10**8)
        h=up((Q(price,10**6)+up(2*g*E))/d)
        info.append((m-c,i,int(S*h)))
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

def cell(m,n,T,info,a,b):
    # a <= S_n <= b, in units 1/S
    U=T.copy()
    U[n]=b
    for j,i,H in info:
        U[j]=min(U[j],(20*H-(20-i)*a+i-1)//i)
    for j in range(m-1,0,-1):U[j]=min(U[j],U[j+1])
    if U[n]<a:return True
    if small(U):return True
    # V_j(x)=min(U_j,b+(j-n)x); change at one rational knot for each j.
    for j,u in enumerate(U):
        if j==n:p,q=0,1
        elif j<n:p,q=b-u,n-j
        else:p,q=u-b,j-n
        if p<0 or p*n>b*q:continue
        B=[min(y*q,b*q+(i-n)*p) for i,y in enumerate(U)]
        if not small(B,q):return False
    return True

def test(m,d,g,data,mixed):
    n=m-params[m][2]
    T,info=lines(m,d,g,data,mixed)
    count=0
    todo=[(0,T[n])]
    while todo:
        a,b=todo.pop()
        if cell(m,n,T,info,a,b):
            count+=1
        else:
            assert b-a>5,(a,b)
            c=(a+b)//2
            todo.extend([(a,c),(c,b)])
    return count
