"""Check the exact constant adjustment on all lower square-trace rows."""
from importlib import import_module
from math import comb
from fractions import Fraction as F
def check():
    # module suffix, fixed number of pairs (zero reads the first field),
    # column of the square cutoff, column of the variance lower threshold
    sets=[('dual64',32,4,1),('joint68',0,6,2),('harmonic70',35,6,2),
          ('tilted88',44,5,1),('active86',43,5,1),('middle84',42,5,1),
          ('middle82',41,5,1),('middle80',40,5,1),('range66',0,5,2)]
    total=0
    for name,pairs,s,l in sets:
        A=import_module('verify'+name)
        B=import_module('replay'+name)
        count=0
        for row in A.source():
            if not row[s]:continue
            assert row[s]>0 and row[l]>=0
            m=pairs or row[0]
            p=F(240,m*(m-1))
            gap=p*(496-comb(2*m,2)*p)
            assert gap==16*p*(m-16)/(m-1)>0
            # Explicit determinant and paired spectra on two particles.
            for spectrum in [[(496,1),(comb(2*m,2)-496,0)],
                             [(1,16-F(240,m)),(comb(2*m,2)-1,p)]]:
                assert sum(a*y for a,y in spectrum)==496
                assert sum(a*(y*(y-p)-(y-p)**2) for a,y in spectrum)==gap
            v=row
            if name=='harmonic70':
                z,h,l0,t0,a,x,q,*rest=row
                v=[x,q,h,l0,a,t0,*rest]
            assert A.read(v)==B.read(row)
            den,index,mu=row[-3:]
            def price(i):
                return mu[i]*(1 if i in index else den)
            t=len(mu)-1-int(bool(row[l]))
            W=price(t)
            L=price(6)
            assert W>0 and L>0
            adjusted=L+W*gap
            # Coefficients other than the constant are identical.
            cutoff=F(row[s],100)
            assert adjusted+W*(comb(2*m,2)*p*p-992*p-cutoff)==L-W*(496*p+cutoff)
            assert L-W*gap+W*(comb(2*m,2)*p*p-992*p-cutoff)!=L-W*(496*p+cutoff)
            count+=1
        print('lower square rows',name,count)
        total+=count
    print('total lower square rows',total)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    check()
