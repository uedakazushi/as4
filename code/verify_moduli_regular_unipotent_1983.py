"""All-parameter contraction of the support-1983 CY slice to Jordan branch I."""
from itertools import product

import sympy as sp

from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks
from verify_moduli_regular_unipotent_cy import cyclic_source, pair_bases, rotations
from verify_semisimple_orders_five_ten import WORDS, indices


MASK = 1983
WEIGHTS = (2, 1, 3, 0)
NECKLACES = [tuple("abcd".index(a) for a in WORDS[j]) for j in indices(MASK)]


def verify_cy_slice():
    A, B, X, Y, r = sp.symbols("A B X Y r", nonzero=True)
    values = (A, X, Y, 1, -1/r, -1, r, 1, -1, B)
    matrix = sp.zeros(16)
    for word, value in zip(NECKLACES, values):
        for k, (i,j,m,n) in enumerate(rotations(word)):
            matrix[4*i+j, 4*m+n] = (-1)**k*value
    bins = [[4*i+j for i,j in product(range(4), repeat=2) if WEIGHTS[i]+WEIGHTS[j] == d]
            for d in range(7)]
    block2 = matrix.extract(bins[2],bins[4])
    block3 = matrix.extract(bins[3],bins[3])
    assert sp.expand(block2[:2,:2].det() - A*B + X) == 0
    minors = [sp.factor(block3[:3, cols].det()) for cols in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]]
    assert sp.factor((Y*(r*r-1)-2*X*r)/r) in minors or sp.factor((2*X*r-Y*(r*r-1))/r) in minors
    assert matrix.subs({X:A*B, Y:2*A*B*r/(r*r-1)}).rank() == 6
    phases = [sum(k*WEIGHTS[a] for k,a in enumerate(w)) for w in NECKLACES]
    assert tuple((phases[3]-p)%10 for p in phases[3:9]) == (0,7,2,1,6,8)


def verify_limit():
    x, t, s, k = sp.symbols("x t s k")
    r = 1+x
    A = 2*x-x*x-t*x**3+s*x**4
    B = -2*x+x*x+t*x**3
    values = (A, A*B, sp.cancel(2*A*B*r/(r*r-1)), 1, -1/r, -1, r, 1, -1, B)
    jets = [sp.Poly(sp.series(v,x,0,6).removeO(), x) for v in values]
    j = -k/3
    b = -k**3*(t+1)/6
    expected = cyclic_source().subs(dict(zip(
        sp.symbols("l a u b c d e f g h"),
        (sp.cancel(b*b/j), j*(-24*b+27*j**3)/4, k**4*s/6, b, b,
         -9*j*j/2, 0, -3*j*j/2, 0, j))))
    for row in product(range(4), repeat=4):
        n = sum(row)
        if n > 6:
            assert expected[4*row[0]+row[1],4*row[2]+row[3]] == 0
            continue
        coeffs = [sum((-1)**p*sp.prod(WEIGHTS[y]**z for y,z in zip(w,row))
                      for p,w in enumerate(rotations(word))) for word in NECKLACES]
        for degree in range(7-n):
            # For n=0 all alternating cyclic coefficients vanish; the sixth jet is unnecessary.
            jet = sp.expand(sum(c*v.nth(degree) for c,v in zip(coeffs,jets)))
            target = expected[4*row[0]+row[1],4*row[2]+row[3]] if degree == 6-n else 0
            assert sp.expand(k**degree*jet + 12*target) == 0

    tau = sp.symbols("tau")
    frame = sp.Matrix([[(tau*w)**n for w in WEIGHTS] for n in range(4)])
    twist = frame*sp.diag(*[(1+tau/4)**w for w in WEIGHTS])*frame.inv()
    jordan = sp.Matrix(4,4,lambda i,j: int(i+1 == j))
    assert twist.applyfunc(lambda e: sp.cancel(e).subs(tau,0)) == (jordan/4).exp()


def verify_unique_component():
    variables = sp.symbols("l a u b c d e f g h")
    point = (4, -sp.Rational(21,4), 5, 2, 2, -sp.Rational(9,2), 0, -sp.Rational(3,2), 0, 1)
    top = cyclic_source().subs(dict(zip(variables,point)))
    jordan = sp.Matrix(4,4,lambda i,j: int(i+1 == j))
    relations = sp.kronecker_product(sp.eye(4),(-jordan/4).exp())*top*pair_bases()[1]
    assert theta_ranks(DomainMatrix.from_Matrix(relations).convert_to(sp.QQ)) == (44,44)


if __name__ == "__main__":
    verify_cy_slice()
    verify_limit()
    verify_unique_component()
    print("PASS: rank-44 tangent, CY 1983 chart, all 256 tensor limits on branch I, and the regular unipotent twist.")
