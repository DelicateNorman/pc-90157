from math import lcm,factorial
from itertools import permutations
from phasecoeff80 import initial, polys,table
DEN=10**15
"""Newton moments, translated Taylor bounds and endpoint comparison."""
from functools import cache
from math import comb as C
from collections import defaultdict
from fractions import Fraction as R
def positive(p):
    # Substitute each variable by +/- u/(1+u). Group identical signed
    # exponent rows, then check monomial coefficients against the bound.
    p=p.copy()
    p[()]-=sum(abs(x) for v,x in p.items() if len(v)>4)
    assert all(max(t,default=2)<=24 for t in p if len(t)<=4)
    D=lcm(*(v.denominator for v in p.values()))
    terms=defaultdict(int)
    for v,x in p.items():
        if len(v)>4:continue
        for w in permutations([0]*(4-len(v))+[j-2 for j in v]):
            terms[w]+=int(D*x)
    vectors=[[C(22-i,abs(k)-i)*(-1 if k<0 and i%2 else 1)
              if i<=abs(k) else 0 for i in range(23)] for k in range(-22,23)]
    def walk(nodes,items,depth):
        groups=defaultdict(list)
        for exp,c in items.items():groups[exp[:-1]].append((exp[-1],c))
        count=0
        if depth==1:
            for vec in nodes:
                assert sum(vec[i]*c for i,c in groups[()])>0
            return len(nodes)
        for j,vec in enumerate(nodes):
            next_terms={p:sum(vec[i]*c for i,c in expr) for p,expr in groups.items()}
            count+=walk(nodes[:j+1],next_terms,depth-1)
        return count
    return walk(vectors,terms,4)



def expression(g):
    m=40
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
        out[p]=[R(u.get(p,0)*65,16*Z),A,B,H,J]
    return {k:[v/(Z*DEN**2) for v in r]for k,r in out.items()}, {p:R(v,Z*DEN)for p,v in combine(g).items()}
def coupon(g,target,a,b=0,r=0,odd=1):
    assert all(k%2==odd or not x for k,x in enumerate(g))
    N=32;edge=R(31,10)
    z=[((-1)**(k//2)*(a**k+r*b**k)/factorial(k) if k%2==odd else R(0))-(R(g[k],DEN) if k<len(g) else R(0)) for k in range(N+1)]
    tail=((a*edge)**(N+1)+abs(r)*(b*edge)**(N+1))/factorial(N+1)
    h=edge/464
    for j in range(232):
        y=(2*j+1)*h
        val=sum(abs(sum(z[k]*C(k,i)*y**(k-i) for k in range(i,N+1)))*h**i for i in range(N+1))
        assert val+tail<target,(j,float(val+tail),float(target))
def prove():
    k=R(2141,10000)
    gap=R(313,500)
    assert gap*40==360-R(33496,100)
    coupon(initial,R(3,40000),R(41,25))
    v=R(16,65)
    def mo(b):
        h0=sum(C(b,i)*C(40-b,16-i)*(40*i-16*b)**4 for i in range(min(16,b)+1))
        return R(h0,C(40,16)*(40*b*(40-b))**2)/v**2
    assert mo(1)<mo(20)<R(589,200)
    lit=R(3159,10000)
    test=expression(initial)[0]
    W={p:(s-100*z/13-w/R(8,125)-y/R(134,125))*R(7,10)**(sum(p)-2*len(p))for p,(s,z,_,w,y)in test.items()}
    W[()]-=lit
    assert positive(W)==194580
    assert lit*R(6,5)**2<4*v*R(49,100)
    assert R(225,100)*R(1,400)+R(112,100)*gap+2*R(214175,1000000)**2/lit<1
    top=k
    for data,(f,g,h) in reversed(list(zip(table,polys))):
        lo,hi,r,a,b,t,L,H,x,u,v,c=[R(y,1000)for y in data[:12]]
        lo/=10;hi/=10
        assert top==hi>lo
        top=lo
        l=R(data[12],10000)
        e0,e1,e2=[R(y,10**6)for y in data[13:]]
        coupon(f,e0,t)
        coupon(g,e1,L,H,x)
        coupon(h,e2,L,H,-x,0)
        assert all(2*R(16,65)*q>R(3)*(R(16,65))**2*q**3/3+e1 for q in (L,H))
        d=a*R(19,20)-1
        j=a*R(37,20)-1
        assert min(d-u,j-v,u,v,c,b,l)>0
        assert 64*49>l*36*260
        m=expression(f)[0]
        W={p:(s-z/b-(w/(d-u)+y/(j-v))*(1+c))*R(7,10)**(sum(p)-2*len(p)) for p,(s,z,_,w,y) in m.items()}
        W[()]-=l
        assert positive(W)==194580
        G=expression(g)[0]
        E,M=expression(h)
        B=(1+x)*k+e1+e2
        for endpoint in hi,lo:
            price=1-(1+c)*((k+e0)**2/l+b*endpoint**2)-endpoint**2-a*(gap+endpoint**2)
            assert price>0 and 64*r*r*price>65*(k*k-endpoint**2)
            def value(p):
                s,_,_,w,y=G.get(p,[0]*5)
                _,o,z,w1,y1=E.get(p,[0]*5)
                score=s-w/d-y/j-z/c-w1/u-y1/v
                return (price*score-o*endpoint**2+2*endpoint*B*M.get(p,0))*r**(sum(p)-2*len(p))
            W={p:value(p)for p in set(G)|set(E)|set(M)}
            W[()]-=B**2
            assert positive(W)==194580
        print('Newton',hi,lo,len(m),len(W),flush=True)
    assert top==R(1,20)
if __name__=='__main__':prove()
