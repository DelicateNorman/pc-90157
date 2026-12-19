"""Controls for the paired equality values and the signed exterior products."""
from fractions import Fraction as Q
from checkprimitive80 import bracket_signs,checks,tangent,nuclear,cross
def trial():
    values=[(1802625,1798),(101547875,91698),(259748775,213962),(40405365,30566),
            (55797885,38998),(1141320375,740962),(39443625,23902)]
    row=[1]
    for n in range(1,40):
        row=[a+b for a,b in zip(row+[0],[0]+row)]
        if n==16:choose=row[8]
        if n==32:assert row[16]==601080390
        if n>=33:
            y=Q(choose**2*row[16],row[8]**2)
            assert y==Q(*values[n-33])
            print('paired count',n,row[16],row[8],choose,y)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    bracket_signs();checks();tangent();nuclear();trial();cross()
