"""A polynomial quantum degeneration of the entire third regular-unipotent chart."""
import sympy as sp

from verify_moduli_regular_unipotent_cy import a, b, d, e, f, g, h, l, u, c, cyclic_source, pair_bases


def skew(left, right):
    return sp.kronecker_product(left,right)-sp.kronecker_product(right,left)


def verify():
    jordan = sp.Matrix(4,4,lambda i,j: int(i+1 == j))
    operator = -(c*skew(jordan,jordan**2) + u*skew(jordan,jordan**3)
                 + l*skew(jordan**2,jordan**3))/2
    _,exterior = pair_bases()
    rank_six = cyclic_source().subs({a:0,b:0,d:0,e:0,f:0,g:0,h:0})*exterior
    # Normalize the six orbit contractions to the standard exterior basis.
    basis_change = exterior.T*rank_six/2
    assert basis_change.det() != 0 and not basis_change.det().free_symbols
    assert (sp.eye(16)+operator)*exterior*basis_change == rank_six
    assert sp.eye(4)-jordan/4+jordan**2/32-jordan**3/384 == (-jordan/4).exp()
    print('PASS: all three coefficients of the third chart and the polynomial quantum arc.')


if __name__ == '__main__':
    verify()
