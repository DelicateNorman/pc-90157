"""Price the change from the stored trial record using only the first cap stage."""
from terminal import Q,up,G,C,Path,json
import terminal as f
assert __debug__
def odd(n):
    def pol(j,r):
        return sum((-1)**a*C(n-j,a)**2*C(j,r-a) for a in range(r+1))
    def cost(j):
        a=pol(j,1)-Q(n*n,72)
        b=pol(j,2)-Q(C(n,2)**2,C(72,2))-a*Q((n-1)**2,70)
        c=pol(j,3)-Q(C(n,3)**2,C(72,3))-a*Q(C(n-1,2)**2,C(70,2))-b*Q((n-2)**2,68)
        return pol(j,3)+(a*Q(97,6) if n==19 else a*Q(4,5)+c*Q(271,500))
    return max(cost(j) for j in range(1,n+1,2))
def certificate(y):
    assert odd(19)*59 < 266**2 and odd(37)*266 < 1486**2
    q=Q(298,10**5);q1=Q(105,10**4)
    assert q+Q(4*259,50*51)+Q(2*1496,32*33) > q1+Q(4*266,50*51)+Q(2*1486,32*33)
    assert 58/q>60/q1
    print('odd',odd(19),odd(37))
    assert len(y)==956 and min(y[-1],y[122],y[-23])>0
    return Q(y[-1],y[122]),Q(y[-23],y[122]),(58/q-60/q1)*Q(1296,4*69**2)
def difference(L,U,large):
    p=Q(225,1890)
    assert Q(11,100)<p<Q(312,2556)
    top=Q(47,6)-Q(555,1000)
    X=Q(11,10)
    x=Q(115 if large else 100,100)+Q(7276,1000)-U
    assert U<=top and x<U
    assert x>X or L>=p
    V=60 if x>X else (L-p)**2
    delta=(top-p)**2*(top-X)-(U-p)**2*(U-x)+(X-x)*V
    common=(saved/8-Q(9,4)*Q(82,100)/Q(110108,100000)) if large else 0
    return tail*delta+co*common
def floor(L,U,large):
    f.L=L;f.U=U
    e=G(L)
    f.g0=Q(1,36)
    f.g1=e
    if L>=Q(13,2):
        f.g1=min(e,Q(1578,1000)/L**2)
        f.g0=max(f.g0,(Q('1.577356')-6*Q('.486281')**2*(Q('7.278107')-L))/U**2)
    assert Q(1,36)<=f.g0<f.g1<=e< Q(2,36)
    f.om=up((e-Q(1,36))/36)
    if L>=Q('7.24'):
        f.om=min(f.om,up(Q('.347163')/L**3-f.g0**2))
    rad=18*e-Q(1,2)
    if not large:rad=min(rad,up((2*f.g1-Q(1,18))/8))
    a=(3*L-Q('9.153'))/2
    b=min(Q('6.819'),Q(14,47)*(3*U+2*rad))
    assert 0<a<b and rad>0
    return f.cell(a,b,Q(1,2)-rad,Q(1,2)+rad)

def coverage(levels):
    assert levels[0]==0 and levels[-1]==7276 and len(levels)==19
    assert all(i<j for i,j in zip(levels,levels[1:]))

def strict(b,need):
    assert b>need
    return b-need

def run(y):
    f.prefix()
    global tail,co,saved
    tail,co,saved=certificate(y)
    print('multipliers',float(tail),float(co),float(saved))
    levels=[0,6300,6500,6700,6850,6950,7050,7100,7150,7175,7200,7220,7240,7250,7260,7265,7270,7273,7276]
    coverage(levels)
    margins=[]
    for l,u in zip(levels,levels[1:]):
        out=[]
        for large in [False,True]:
            L,U=Q(l,1000),Q(u,1000)
            need=Q(2237,10)-difference(L,U,large)
            b=floor(L,U,large) if l else Q(0)
            margin=strict(b,need)
            margins.append(margin)
            out.append([round(float(a),7) for a in (b,need,margin)])
        print(l,u,out,flush=True)
    assert len(margins)==36 and min(margins)>Q('0.3767')
    print('strict comparisons',len(margins),'minimum margin',float(min(margins)))
if __name__=='__main__':
    import prefix,records
    prefix.run()
    run(records.run())
