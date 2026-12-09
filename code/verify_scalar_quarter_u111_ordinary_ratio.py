"""Force each ordinary U111 nil ratio onto one explicit quadratic field."""
from flint import fmpq_mpoly_ctx

from scalar_quarter_u111_ordinary_mark import graph,pfaffians


def verify():
    ring = fmpq_mpoly_ctx.get(('a','h','k','U','g','p','q','t'))
    a,h,k,U,g,p,q,t = ring.gens()
    matrix,v,scale = graph(ring,(a,h,k,U,g),(p,q,t))
    pf = pfaffians(matrix)
    P = pf(tuple(range(6)))
    F = pf(tuple(range(6))+(9,11))
    assert P and (k*k-2*k-1)*F==2*(k*k+2*k-1)*P*a*a*scale
    assert not P%(U**2*(a-g)*(k*k-2*k-1))
    print('PASS: every ordinary U111 nil ratio satisfies k^2+2k-1=0, on all coefficient fibres.')


if __name__=='__main__':
    verify()
