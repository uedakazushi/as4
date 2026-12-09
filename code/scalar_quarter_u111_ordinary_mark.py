"""Native ordinary single-mark incidence and its dense rational parametrization."""
from functools import cache

from flint import fmpq_mpoly_ctx

from scalar_quarter_u111_positive_phase_graph import base, primitive


@cache
def native_rows():
    ring = fmpq_mpoly_ctx.get(('x','y','a','h','k'))
    x,y,a,h,k = ring.gens()
    z,o = ring.constant(0),ring.constant(1)
    unknown = (0,1,2,4,6,7,8,9,11)
    frame = [(k if n<6 else o)*sum((f.compose(x,y)*t for f,t in zip(col,(o,a,h))),z)
             for n,col in enumerate(zip(*(base.word(2,j) for j in (0,1,3))))]
    units = (k-1,k+1)
    rows = {}
    for i,row in enumerate(base.matrix()):
        r = [sum((f.compose(x,y)*t for f,t in zip(col,frame)),z) for col in zip(*row)]
        rows[i] = primitive([r[j]+r[3]*v for j,v in zip(unknown,(0,0,0,0,0,-2,x,0,-y))]+[
                r[10]-a*r[5]+r[3]*(-x*a-y-2*h)],units)
    pivots = []
    for i,j in ((0,2),(2,0),(4,3),(10,4)):
        pivot = rows.pop(i)
        assert pivot[j] and primitive([pivot[j]],units)[0].is_constant()
        pivots.append((j,pivot))
        for label,r in rows.items():
            if r[j]:
                rows[label] = primitive([pivot[j]*f-r[j]*g for f,g in zip(r,pivot)],units)
    assert [i for i,r in rows.items() if any(r)]==[6,8]
    U,V = x*a-a*a+h,y*a+a*h-1
    eq = [z]*10
    eq[6],eq[8],eq[9] = (k*k-1)*U,(k*k-1)*V,2*k*(a*U-V)
    assert rows[8]==primitive(eq,units)
    R = rows[6]
    assert R[1]==a*(k*k-1) and R[7]==-2*(k*k-1)*(a**3+1)
    return unknown,pivots+[(1,R)]


def graph(ring,params,free):
    """Use V=gU and leave the three affine phases b7,b9,b11 free."""
    a,h,k,U,g = params
    p,q,t = free
    z,o = ring.constant(0),ring.constant(1)
    X,Y = a*a-h+U,1-a*h+U*g
    def lift_row(row):
        m = max((i+j for f in row for i,j,*_ in f.to_dict()),default=0)
        return [sum((c*X**i*Y**j*a**(m-i-j+l)*h**b*k**n
                     for (i,j,l,b,n),c in f.to_dict().items()),z) for f in row]
    unknown,pivots = native_rows()
    d = k*k-1
    vals = {5:d*p,6:g*(2*k-d*t)-2*k*a,7:d*q,8:d*t,9:d}
    for j,row in reversed(pivots):
        row = lift_row(row)
        num = -sum((row[l]*v for l,v in vals.items()),z)
        den = row[j]
        gcd = num.gcd(den)
        vals = {l:v*(den/gcd) for l,v in vals.items()}
        vals[j] = num/gcd
    scale = vals[9]*a
    v = {unknown[j]:w*a for j,w in vals.items() if j!=9}
    v[5],v[10] = -a*scale,scale
    v[3] = (X*(v[5]+v[8])-Y*(v[10]+v[11]))/a-2*v[7]-2*h*scale
    def coeff(f):
        return sum((c*X**i*Y**j*a**(2-i-j) for (i,j),c in f.to_dict().items()),z)
    matrix = [[sum((v[j]*coeff(f) for j,f in enumerate(col)),z) for col in row] for row in base.matrix()]
    return matrix,v,scale


def pfaffians(matrix):
    o = matrix[0][0]*0+1
    @cache
    def pf(ids):
        if not ids:
            return o
        return sum(((-1)**(j+1)*matrix[ids[0]][k]*pf(ids[1:j]+ids[j+1:])
                    for j,k in enumerate(ids[1:],1)),o*0)
    return pf
