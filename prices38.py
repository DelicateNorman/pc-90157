from fractions import Fraction as Q
from pathlib import Path
table=[row.split() for row in Path(__file__).with_name('coeffs38.txt').read_text().splitlines()[1:]]
def vals(i):return list(map(Q,table[i]))
def params60(i):
 p,h,k,V,r,L,M,a,b,c,S,m,u,v,x,y,e,d,q,s,tol,w,z,D=vals(i)
 l=56-p
 j=Q(1,2)-3*x+d+q+(l+6*m/(l+1))/(4*e)
 A=(3*y*(1-(p-2)/56))**2/(4*d)
 B=(3*y*(1-(p-1)*(p-2)/3192))**2*(V+2*z*r)/(4*q*(1+2*z*k))
 return h,V,k,r,x,y,e,j,A*S,A*M+B,A*u,A*v

triples=[(8,11,11),(9,10,11)]
thresholds=[(395,585,109),(345,791,123)]
eta60=[(618,525,525),(573,541,513)]
prefix60=[{1:17972,2:17593,3:16741,4:15703},{}]
def chain(groups):
    tests=[]
    use=[]
    for g in groups:
        for i,label in g:
            for t in [0,1]:tests.append(use+[(i,label,t)])
        use=[(i,label,-1)for i,label in g]
    return tests+[use]
def three(t):return [(i,t+i)for i in range(3)]
plans=[chain([three(0)]),chain([three(i)for i in (3,6,9)])]
