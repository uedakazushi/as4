#!/usr/bin/env python3
"""Exact certificates for the rank-two Schur boundary, over Q.

The script checks the inverse-free block description, the 2x2 commutative
matrix reduction, an algebraic curve from the rank-two stratum to the
invertible Schur source, and the rank-two endpoint's degree-three tangent
certificate.  The irreducibility proof of the entire rank-two source is in
the manuscript.  No AS-regularity inference from finite apolar ranks is used.

Dependencies: Python 3, SymPy, and the repository's moduli_tangent.py.
Run from the code directory, or put that directory on PYTHONPATH.
"""
from itertools import combinations_with_replacement, product
import json
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from moduli_tangent import build_tangent_data, rank_minor

TRIPLES = list(combinations_with_replacement(range(3), 3))
WEDGES = [(1, 2), (2, 0), (0, 1)]


def zero(expr):
    return sp.cancel(sp.expand(expr)) == 0


def rank(matrix):
    return DomainMatrix.from_Matrix(matrix.applyfunc(sp.expand)).convert_to(sp.QQ).rank()


def curvature(cubic, H):
    f = lambda i, j: sp.Matrix([cubic[tuple(sorted((r, i, j)))] for r in range(3)])
    return sp.Matrix(3, 3, lambda a, b: sp.expand((
        f(WEDGES[a][0], WEDGES[b][1]).T * H * f(WEDGES[a][1], WEDGES[b][0])
        - f(WEDGES[a][0], WEDGES[b][0]).T * H * f(WEDGES[a][1], WEDGES[b][1])
    )[0]))


def coefficients(cubic, H, g, lam):
    h = H * g
    P = sp.Matrix(3, 3, lambda a, b: sum(
        h[r] * cubic[tuple(sorted((r, a, b)))] for r in range(3)))
    K = curvature(cubic, H)
    E = (lam**2 * sp.eye(3) - K * P) * H + K
    return P, K, E


def verify_rank_two_reduction():
    a, b, p, c, q, u0, d, r, u1, ell = sp.symbols('a b p c q u0 d r u1 ell')
    cubic = dict(zip(TRIPLES, [a, b, p, c, q, u0, d, r, u1, ell]))
    K = curvature(cubic, sp.diag(1, 1, 0))
    L0 = sp.Matrix([[a, b], [b, c]])
    L1 = sp.Matrix([[b, c], [c, d]])
    T = sp.Matrix([[p, q], [q, r]])
    assert zero(K[2, 2] + (L0*L1-L1*L0)[0, 1])
    assert zero(K[0, 2] + (L1*T-T*L1)[0, 1])
    assert zero(K[1, 2] - (L0*T-T*L0)[0, 1])
    assert all(zero(e) for e in K[:2, :2] - T.adjugate()**2
               + (u0*L0+u1*L1).adjugate())
    # The isotropic-cube deformation in the proof preserves all cubic
    # symmetries and gives independent commuting slices for s != 0.
    s, v = sp.symbols('s v')
    N = sp.Matrix([[1, sp.I], [sp.I, -1]])
    M0 = s*sp.eye(2)+v*N
    M1 = sp.I*s*sp.eye(2)+sp.I*(v-s)*N
    assert N*N == sp.zeros(2)
    assert all(zero(e) for e in M0*M1-M1*M0)
    assert zero(M0[0, 1]-M1[0, 0])
    assert zero(M0[1, 1]-M1[0, 1])
    assert zero(sp.det(sp.Matrix([[s, sp.I*s], [v, sp.I*(v-s)]]))+sp.I*s**2)
    return {'commutator_identities': 3, 'curvature_block_identity': True,
            'isotropic_deformation_independence_minor': '-I*s**2'}


def verify_algebraic_curve():
    t, q = sp.symbols('t q')
    cubic = dict(zip(TRIPLES, [2, 0, 0, t*q, 0, 5, 3, 0, 7, 11]))
    H = sp.diag(1, 1, t)
    k0 = -21+t*(49-5*q)
    k1 = -10+25*t
    k01 = 7*t*(q-5)
    delta = sp.expand(k0*k1-k01**2)
    g = sp.Matrix([(delta+k1)/(2*delta), -7*(q-5)/(q*delta), 0])
    P, K, equations = coefficients(cubic, H, g, sp.S.One)
    expected_K = sp.Matrix([[k0, k01, 0], [k01, k1, 0], [0, 0, t*q*(t*q-2)]])
    assert all(zero(e) for e in K-expected_K)
    Q = sp.expand(-42*(q-5)+t*q**2*(delta+k1)-2*q*delta-2*q*k0)
    assert sp.expand(Q.subs(t, 0)) == 210*(1-2*q)
    assert sp.diff(Q, q).subs({t: 0, q: sp.Rational(1, 2)}) == -420
    residual = 3*g[1]+t*q*g[0]-1-k0/delta
    assert zero(Q-2*q*delta*residual)
    last = 1+q*(t*q-2)-t*q*(t*q-2)*(5*g[0]+7*g[1])
    assert zero(last-q*(2-5*t)*residual)
    # All nine inverse-free Schur equations vanish in Q[t,q]/(Q),
    # after denominators known to be units at the endpoint are cleared.
    polynomial_Q = sp.Poly(Q, t, q)
    checked = 0
    for entry in equations:
        numerator = sp.cancel(entry).as_numer_denom()[0]
        remainder = sp.rem(sp.Poly(numerator, t, q), polynomial_Q)
        assert remainder.is_zero
        checked += 1
    point = {t: 0, q: sp.Rational(1, 2)}
    assert delta.subs(point) == 210
    assert g.subs(point) == sp.Matrix([sp.Rational(10, 21), sp.Rational(3, 10), 0])
    D = P.row_join(sp.eye(3)).col_join(sp.eye(3).row_join(K))
    assert D.subs(point).det() == -210
    assert zero(K.det()-delta*t*q*(t*q-2))
    endpoint = {triple: value.subs(point) if hasattr(value, 'subs') else value
                for triple, value in cubic.items()}
    return endpoint, H.subs(point), g.subs(point), {
        'field': 'Q', 'implicit_equation': str(Q),
        'endpoint_t': 0, 'endpoint_q': '1/2', 'implicit_derivative': -420,
        'endpoint_delta': 210, 'endpoint_det_D': -210,
        'schur_equations_checked_mod_Q': checked,
        'det_H': 't', 'det_K': 'Delta*t*q*(t*q-2)',
    }


def relation_matrix(cubic, H, g):
    f = lambda i, j: sp.Matrix([cubic[tuple(sorted((r, i, j)))] for r in range(3)])
    P, K, equations = coefficients(cubic, H, g, sp.S.One)
    assert equations == sp.zeros(3)
    def phi(word):
        n = word.count(0)
        w = [x-1 for x in word if x]
        if n == 4:
            return (g.T*H*g)[0]
        if n == 3:
            return g[w[0]]
        if n == 2:
            return P[w[0], w[1]]
        if n == 1:
            p = word.index(0)
            w = [x-1 for x in word[p+1:]+word[:p]]
            return cubic[tuple(sorted(w))]+sp.LeviCivita(*w)
        i, j, k, l = w
        return (f(i,j).T*H*f(k,l)+f(i,l).T*H*f(j,k)-f(i,k).T*H*f(j,l))[0]
    tensor = sp.Matrix(16, 16, lambda a, b: phi([a//4, a%4, b//4, b%4]))
    assert tensor == tensor.T
    assert all(tensor[4*a+b, 4*c+d] == tensor[4*d+a, 4*b+c]
               for a, b, c, d in product(range(4), repeat=4))
    basis = sp.zeros(16, 6)
    for i in range(3):
        basis[i+1, i] = 1
    for j, (a, b) in enumerate(WEDGES):
        basis[4*(a+1)+(b+1), j+3] = sp.Rational(1, 2)
        basis[4*(b+1)+(a+1), j+3] = -sp.Rational(1, 2)
    relation = tensor*basis
    assert rank(tensor) == rank(relation) == 6
    assert rank(sp.Matrix(4, 64, list(tensor))) == 4
    return relation


def main():
    reduction = verify_rank_two_reduction()
    cubic, H, g, curve = verify_algebraic_curve()
    relation = relation_matrix(cubic, H, g)
    tangent = build_tangent_data(relation, coefficient_domain=sp.QQ)
    ranks = {name: rank_minor(tangent[name], coefficient_domain=sp.QQ)['rank']
             for name in ['mu', 'theta', 'orbit']}
    assert ranks == {'mu': 44, 'theta': 39, 'orbit': 15}
    print(json.dumps({'status': 'PASS', 'rank_two_reduction': reduction,
                      'algebraic_curve': curve, 'endpoint_tangent_ranks': ranks,
                      'endpoint_tangent_dimension': 21}, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    main()
