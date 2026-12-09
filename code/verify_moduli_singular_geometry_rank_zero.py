#!/usr/bin/env python3
"""Exact identities for the rank-zero joint-contraction stratum.

The mathematical proof uses normalization P=I, lambda=1; the nondegenerate
three-dimensional form on Z_2; and orthogonal diagonalization after an etale
one-parameter deformation.  This program verifies the universal curvature
identities, the full diagonal 14641 apolar source, its already certified
Y-smooth seed, and all six relations identifying a dense diagonal open with
the three-square family T3.  It does not infer AS regularity or a closure
identity from finite Frobenius data; those steps use the manuscript proofs.
"""
from itertools import product
import json
import sympy as s
from moduli_tangent import build_tangent_data, rank_minor, relation_matrix
from verify_moduli_singular_schur_candidate import rank_three_candidate


def outer(Q, R=None):
    if R is None:
        R = Q
    return s.Matrix(9, 1, list(Q)) * s.Matrix(9, 1, list(R)).T


def curvature(A):
    wedges = [(1, 2), (2, 0), (0, 1)]
    return s.Matrix(3, 3, lambda a, b:
        A[3*wedges[a][0]+wedges[b][1],
          3*wedges[a][1]+wedges[b][0]]
        - A[3*wedges[a][0]+wedges[b][0],
            3*wedges[a][1]+wedges[b][1]])


def zero(M):
    assert all(s.cancel(x) == 0 for x in M)


def top(A, d):
    def pair(i, j, k, l):
        return A[3*i+j, 3*k+l]

    def phi(word):
        count = word.count(0)
        if count == 4:
            return d
        if count == 3:
            return s.S.Zero
        if count == 2:
            w = [a-1 for a in word if a]
            return s.Integer(w[0] == w[1])
        if count == 1:
            q = word.index(0)
            w = [a-1 for a in word[q+1:]+word[:q]]
            return s.LeviCivita(*w)
        i, j, k, l = [a-1 for a in word]
        return pair(i, j, k, l)+pair(i, l, j, k)-pair(i, k, j, l)
    return s.Matrix(16, 16, lambda a, b:
                    phi([a//4, a%4, b//4, b%4]))


def verify_universal_curvature():
    q = s.symbols('q0:6')
    Q = s.Matrix([[q[0], q[3], q[4]],
                  [q[3], q[1], q[5]],
                  [q[4], q[5], q[2]]])
    I = s.eye(3)
    zero(curvature(outer(Q))+Q.adjugate())
    zero(curvature(outer(I, Q)+outer(Q, I))-(Q-s.trace(Q)*I))
    R = Q
    A = R.adjugate()-(1+s.trace(R.adjugate()))*I/2
    zero(curvature(outer(I, A)+outer(A, I)+outer(R))-I)
    x, y, z, c, delta = s.symbols('x y z c delta')
    rows = [[1, x, delta/(c-y*z)], [1, y, delta/(c-x*z)],
            [1, z, delta/(c-x*y)]]
    expected = c*delta*(x-y)*(x-z)*(y-z)/((-c+x*y)*(-c+x*z)*(-c+y*z))
    zero(s.Matrix([s.Matrix(rows).det()-expected]))
    return {'generic_independence_determinant': str(expected),
            'rank_one_curvature': '-adj(Q)',
            'polar_identity': 'Q-tr(Q)I',
            'isotropic_d_zero_formula': True}


def verify_diagonal_source():
    a = s.symbols('a0:3')
    G = s.diag(*[x+1 for x in a])-s.ones(3)
    one = s.ones(3, 1)
    d = s.cancel((one.T*G.inv()*one)[0])
    A = s.zeros(9)
    for i, j in product(range(3), repeat=2):
        A[4*i, 4*j] = G[i, j]
    zero(curvature(A)-s.eye(3))
    M = top(A, d)
    inds = [1, 2, 3, 5, 10, 15]
    R = M[:, inds]
    B = s.diag(s.eye(3), G)
    zero(M.extract(inds, inds)-B)
    zero(M-R*B.inv()*R.T)
    assert all(s.cancel(M[4*i+j, 4*k+l]-M[4*l+i, 4*j+k]) == 0
               for i, j, k, l in product(range(4), repeat=4))
    seed, _ = rank_three_candidate()
    zero(M.subs(dict.fromkeys(a, 0))-seed)
    tangent = build_tangent_data(R.subs(dict.fromkeys(a, 0)),
                                 coefficient_domain=s.QQ)
    ranks = {name: rank_minor(tangent[name], coefficient_domain=s.QQ)['rank']
             for name in ['mu', 'theta', 'orbit']}
    assert ranks == {'mu': 44, 'theta': 39, 'orbit': 15}
    return {'det_G': str(s.factor(G.det())),
            'd': str(s.factor(d)), 'fixed_gram_basis': inds,
            'rank_factorization_all_coefficients': True,
            'seed_tangent_ranks': ranks,
            'AS_at_arbitrary_point': 'not_asserted'}


def verify_T3_identification():
    """Verify (RZ10)--(RZ12) on b_i=t_i^2 != 0 and det G != 0.

    G=diag(b_i)-11^t and the original six columns are taken directly from
    its quartic top, rather than independently guessing a presentation.
    The coordinate change is X_i=i*t_i*x_i, with v unchanged.
    """
    t = s.symbols('t0:3', nonzero=True)
    b = [x*x for x in t]
    G = s.diag(*b)-s.ones(3)
    A = s.zeros(9)
    for i, j in product(range(3), repeat=2):
        A[4*i, 4*j] = G[i, j]
    d = s.cancel((s.ones(1, 3)*G.inv()*s.ones(3, 1))[0])
    old = top(A, d)[:, [1, 2, 3, 5, 10, 15]]

    alpha = [s.I*t[i]/(t[(i+1) % 3]*t[(i+2) % 3]) for i in range(3)]
    gamma = 1+sum(alpha[i]*alpha[(i+1) % 3] for i in range(3))
    zero(s.Matrix([gamma-(1-sum(1/x for x in b)),
                   G.det()-s.prod(b)*gamma]))
    polynomials = []
    for coefficient, (i, j, k) in zip(alpha, [(1, 2, 3), (2, 3, 1), (3, 1, 2)]):
        polynomials.append({(0, i): 1, (i, 0): 1,
                            (j, k): -coefficient, (k, j): coefficient})
    polynomials += [{(1, 1): 1, (2, 2): -1},
                    {(2, 2): 1, (3, 3): -1},
                    {(0, 0): 1, (1, 1): -gamma}]
    three_square = relation_matrix(polynomials)
    generator_change = s.diag(1, *[s.I*x for x in t])
    substituted = s.kronecker_product(generator_change,
                                      generator_change)*three_square
    # Columns: i*t_i*M_i; -Q0+Q1; -Q1+Q2; sum c_i*Q_i.
    c = [1-1/b[1]-1/b[2], 1/b[1], 1/b[2]]
    column_change = s.diag(*[s.I*x for x in t], 1, 1, 1)
    column_change[3:, 3:] = s.Matrix([[-1, 0, c[0]],
                                     [1, -1, c[1]],
                                     [0, 1, c[2]]])
    zero(substituted-old*column_change)
    zero(s.Matrix([column_change.det()+s.I*s.prod(t)]))
    # Nonempty dense open in the irreducible diagonal source, not a
    # purported pointwise three-square presentation at b_i=0.
    seed = dict.fromkeys(t, 1)
    assert G.det().subs(seed) == -2
    assert [x.subs(seed) for x in alpha] == [s.I, s.I, s.I]
    assert gamma.subs(seed) == -2
    return {'coefficient_field': 'Q(i)(t0,t1,t2)',
            'open_conditions': 't0*t1*t2*det(G) != 0',
            'three_square_parameters': list(map(str, alpha)),
            'gamma_identity': 'gamma=det(G)/(b0*b1*b2)=1-sum(1/b_i)',
            'all_six_relation_identity': True,
            'relation_change_determinant': str(-s.I*s.prod(t)),
            'dense_open_witness': 'a_i=0; b_i=t_i=1; alpha_i=i; gamma=-2',
            'scope': 'Exact coordinate and relation identities; closure equality uses the full stratum deformation and all-parameter AS proofs.'}


if __name__ == '__main__':
    print(json.dumps({'status': 'PASS', 'field': 'Q',
                      'curvature': verify_universal_curvature(),
                      'diagonal_source': verify_diagonal_source(),
                      'T3_identification': verify_T3_identification()},
                     ensure_ascii=False, indent=2))
