"""Universal coefficient identities for the four ordinary mixed-rank-five strata."""
import sympy as sp

from verify_moduli_mixed_five_xp_closure import diagonal_relations, relations
from verify_scalar_minus_zero_rank_five_complement_pure import J


def internal_factor():
    r, xi, y, z = sp.symbols('r xi y z', nonzero=True)
    delta, m = 1-r, xi-r/xi
    D = sp.diag(1,-1)
    E = sp.Matrix([[0,1],[0,0]])
    width = sp.kronecker_product(D,sp.eye(2))
    K = sp.diag(1,r,1,r)
    shift = sp.kronecker_product(D,D)
    for factor in (E,E.T):
        M = xi*shift+sp.kronecker_product(sp.Matrix([[0,y],[z,0]]),factor)
        G = J*(M-m*shift)*(K*J).inv()
        assert sp.factor((delta*G+m*width).det()-(xi**2-r**2)**2*(xi**2-1)**2/xi**4) == 0
    H = sp.Matrix([[-xi,(xi**2-1)/y],[y,-xi]])
    assert sp.factor((2*H+2*xi*sp.eye(2)).det()**2-16*(1-xi**2)**2) == 0
    eq = xi**2*(delta**2+m**2)
    assert sp.factor(eq.subs(xi,sp.I)) == 4*r
    assert sp.factor(eq.subs(xi,sp.I*r)) == 4*r**3
    ell, v = (r-xi)/(r+xi), (1-xi)/(1+xi)
    d = (delta+m)/(delta-m)
    assert sp.factor(d+ell/v) == 0
    assert sp.factor((xi+1)/(xi-1)+(1+xi)/(1-xi)) == 0


def jordan_divisor():
    ell, z = sp.symbols('ell z')
    g, k, B, P = -(z+1), -2, 2, -(z+1)
    E, h = (z-1)*(z+1), -z
    s, a = ell-1, 1/ell
    v, M = -(1+s*k/g), B/(ell-a)
    N, d = (P-M*g)/(1-a), -ell/v
    G = sp.cancel(M*(1-d))
    assert sp.cancel(G.subs(ell,1)+(z-1)/(z+1)) == 0
    b = g*(d-a)/s
    f = E+N*(d*g+b)
    basis = sp.eye(4)
    basis[0,1], basis[0,2], basis[1,2] = g/s, -N, -M
    mat = sp.kronecker_product(basis,basis)*diagonal_relations(ell,v,d,f,h)
    pivots = [4,12,13,8,11,9]
    assert sp.cancel(mat[pivots,:].det()) == 1
    end = (mat*mat[pivots,:].inv()).applyfunc(sp.cancel).subs(ell,1)
    original = relations(sp.Integer(1),z,1,0)
    assert (original-end*original[pivots,:]).applyfunc(sp.cancel).is_zero_matrix


if __name__ == '__main__':
    internal_factor()
    jordan_divisor()
    print('PASS: all U-only boundary kernels and the diagonal ordinary divisor collision')
