from fractions import Fraction as Q
from pathlib import Path
table=[row.split() for row in Path(__file__).with_name('coeffs36.txt').read_text().splitlines()[1:]]
def vals(i):return list(map(Q,table[i]))
def params60(i):
 p,h,k,V,r,L,M,a,b,c,S,m,u,v,x,y,e,d,q,s,tol,w,z,D=vals(i)
 l=56-p
 j=Q(1,2)-3*x+d+q+(l+6*m/(l+1))/(4*e)
 A=(3*y*(1-(p-2)/56))**2/(4*d)
 B=(3*y*(1-(p-1)*(p-2)/3192))**2*(V+2*z*r)/(4*q*(1+2*z*k))
 return h,V,k,r,x,y,e,j,A*S,A*M+B,A*u,A*v

triples=[(r,18-r,12)for r in range(6,10)]
thresholds=[(480,485,117),(425,550,113),(380,595,110),(365,602,109)]
eta60=[(718,544,544),(667,542,522),(619,554,506),(580,580,499)]
prefix60=[{},{1:17746,2:17355,3:16568,4:15512},{1:17879,2:17499,3:16699,4:15660},{1:17924,2:17553,3:16696,4:15712}]
def chain(groups):
    tests=[]
    use=[]
    for g in groups:
        for i,label in g:
            for t in [0,1]:tests.append(use+[(i,label,t)])
        use=[(i,label,-1)for i,label in g]
    return tests+[use]
def three(t):return [(i,t+i)for i in range(3)]
plans=[chain([[(1,0)]]),chain([three(1)]),chain([three(u)for u in range(4,19,3)]),chain([three(u)for u in range(19,28,3)])]
