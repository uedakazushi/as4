"""Collapse two ordinary U111 marks to equal directions and conjugate quadratic ratios."""
from flint import fmpq_mpoly_ctx

from scalar_quarter_u111_ordinary_mark import base,graph,pfaffians


def verify():
    ring = fmpq_mpoly_ctx.get(('a','h','k','U','g','p','q','t'))
    a,h,k,U,g,p,q,t = ring.gens()
    z,o = ring.constant(0),ring.constant(1)
    matrix,v,scale = graph(ring,(a,h,k,U,g),(p,q,t))
    pf = pfaffians(matrix)
    ss = tuple(range(6))
    P = pf(ss)
    def md(f):
        return f%(k*k+2*k-1)
    unit = a*a*scale
    V,delta = U*g,U*(a-g)
    combo = pf(ss+(8,11))+a*pf(ss+(10,11))
    assert not md(U*combo+(k+1)*delta*P*a*a*(v[11]+scale))
    assert not md(V*combo-(k+1)*delta*P*a*a*(v[8]-a*scale))
    def sub(f,last):
        return md(f.compose(a,h,k,U,g,last,q,-o))
    assert not sub(v[8]-a*scale,p) and not sub(v[11]+scale,p)
    assert not sub(pf(ss+(6,11))+2*P*unit*(h+p),p)
    assert not sub(a*pf(ss+(8,10))-2*P*unit*(a**3+a*h+1+a*U+V),-h)
    marked = [(k if i<6 else o)*sum((f.compose(o,o)*v for f,v in zip(col,(o,a,h))),z)
              for i,col in enumerate(zip(*(base.word(3,j) for j in (0,1,2))))]
    contracted = [sub(sum((f*v for f,v in zip(row,marked)),z),-h) for row in matrix]
    assert not md(contracted[1]+4*unit*(a**3+a*h+1+delta))
    assert not md(a*contracted[3]-4*unit*(a**3+a*h+1-delta))
    print('PASS: both ordinary marks have identical directions, conjugate ratios, and 3h+xa+y=0.')


if __name__=='__main__':
    verify()
