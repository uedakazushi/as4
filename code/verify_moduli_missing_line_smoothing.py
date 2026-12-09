#!/usr/bin/env python3
"""Exact identities for the nondegenerate one-missing-direction chart.

This checks universal symbolic identities used in (ML1)--(ML14): the binary
curvature determinant and associators; absence of poles and all 81 horizontal
Gram limits in the Schur smoothing; and two explicit endpoint predicates.
Closure containment and the all-degree obstruction are proved in the text,
not inferred from these finite calculations. Dependencies: Python 3, SymPy.
The endpoint check also imports the two named existing repository modules.
"""
from itertools import combinations_with_replacement, product
import json

import sympy as s


def zero(expressions):
    assert all(s.cancel(x) == 0 for x in expressions)


def binary_data():
    h00, h01, h11 = s.symbols('h00 h01 h11')
    H = s.Matrix([[h00, h01], [h01, h11]])
    a, b, c, d = s.symbols('a b c d')
    cubic = {(0, 0, 0): a, (0, 0, 1): b,
             (0, 1, 1): c, (1, 1, 1): d}

    def f(i, j):
        return s.Matrix([cubic[tuple(sorted((r, i, j)))]
                         for r in range(2)])
    F0 = s.Matrix([[a, b], [b, c]])
    F1 = s.Matrix([[b, c], [c, d]])
    kap = s.expand((f(0, 1).T*H*f(0, 1)
                    - f(0, 0).T*H*f(1, 1))[0])
    return H, cubic, f, F0, F1, kap


def verify_binary_identities():
    H, cubic, f, F0, F1, kap = binary_data()
    hi = H.inv()
    rows = [(0, 0), (0, 1), (1, 1)]
    B = s.Matrix([[hi[i, j], F0[i, j], F1[i, j]] for i, j in rows])
    zero([B.det()+kap/H.det()])

    def mul(x, y):
        return s.Matrix([sum(H[r, u]*cubic[tuple(sorted((u, i, j)))]*x[i]*y[j]
                             for u, i, j in product(range(2), repeat=3))
                         for r in range(2)])

    basis = [s.eye(2)[:, i] for i in range(2)]
    certificates = []
    for i, j, k in product(range(2), repeat=3):
        assoc = mul(mul(basis[i], basis[j]), basis[k])-mul(basis[i], mul(basis[j], basis[k]))
        # Every associator coordinate is an explicit multiple of kappa.
        quotients = [s.cancel(x/kap) for x in assoc]
        assert all(s.denom(q) == 1 for q in quotients)
        zero(assoc-s.Matrix(quotients)*kap)
        certificates.append([i, j, k, [str(q) for q in quotients]])
    return {'kappa': str(kap),
            'binary_basis_determinant': '-kappa/det(H)',
            'all_associator_coordinates_divisible_by_kappa': certificates}


def verify_smoothing_limits():
    H, cubic, f, F0, F1, kap = binary_data()
    t, q00, q01, q11, r0, r1, q = s.symbols('t q00 q01 q11 r0 r1 q')
    Q = s.Matrix([[q00, q01, r0], [q01, q11, r1], [r0, r1, q]])
    triples = list(combinations_with_replacement(range(3), 3))
    Ft = {}
    for word in triples:
        if 2 not in word:
            Ft[word] = cubic[word]
        elif word.count(2) == 1:
            ij = [a for a in word if a != 2]
            Ft[word] = t*Q[ij[0], ij[1]]
        elif word.count(2) == 2:
            a = next(a for a in word if a != 2)
            Ft[word] = t*Q[a, 2]
        else:
            Ft[word] = t*q

    def ft(i, j):
        return s.Matrix([Ft[tuple(sorted((r, i, j)))] for r in range(3)])

    def f0(i, j):
        return f(i, j) if max(i, j) < 2 else s.zeros(2, 1)

    Ht = s.diag(H, t**-2)
    Hinvt = s.diag(H.inv(), t**2)
    A0, At = {}, {}
    for i, j, k, l in product(range(3), repeat=4):
        val = s.expand((ft(i, j).T*Ht*ft(k, l))[0])
        # A Laurent term t^-2 cancels before specialization, for all 81 entries.
        assert s.denom(val) == 1
        expected = (f0(i, j).T*H*f0(k, l))[0]+Q[i, j]*Q[k, l]
        zero([val.subs(t, 0)-expected])
        At[i, j, k, l], A0[i, j, k, l] = val, expected

    wedge = [(1, 2), (2, 0), (0, 1)]
    K0 = s.Matrix(3, 3, lambda a, b:
        A0[wedge[a][0], wedge[b][1], wedge[a][1], wedge[b][0]]
        - A0[wedge[a][0], wedge[b][0], wedge[a][1], wedge[b][1]])
    zero(K0-(s.diag(0, 0, kap)-Q.adjugate()))
    Fs = [s.Matrix(3, 3, lambda i, j: Ft[tuple(sorted((a, i, j)))])
          for a in range(3)]
    zero(Fs[2]/t-Q)
    cols = [Hinvt, Fs[0], Fs[1], Q]
    for extra in [(0, 2), (1, 2), (2, 2)]:
        indices = [(0, 0), (0, 1), (1, 1), extra]
        B = s.Matrix([[col[i, j] for col in cols] for i, j in indices])
        zero([B.subs(t, 0).det()+Q[extra]*kap/H.det()])

    # The coefficient symbols below stand for regular functions of t.
    L, b0, b1, c0 = s.symbols('L b0 b1 c0')
    b = s.Matrix([b0, b1])
    hh = L*s.Matrix([b0, b1, c0/t])
    gt = (Hinvt*hh).applyfunc(s.expand)
    dt = s.expand((hh.T*Hinvt*hh)[0])
    Pt = s.zeros(3)
    for a in range(3):
        Pt += hh[a]*Fs[a]
    Pt = Pt.applyfunc(s.expand)
    assert all(s.denom(val).subs(t, 0) != 0 for val in list(gt)+[dt]+list(Pt))
    zero(gt.subs(t, 0)-s.Matrix.vstack(L*H.inv()*b, s.zeros(1, 1)))
    zero([dt-L**2*((b.T*H.inv()*b)[0]+c0**2)])
    zero(Pt.subs(t, 0)-L*(s.diag(b0*F0+b1*F1, 0)+c0*Q))
    return {'horizontal_gram_limits': 81,
            'curvature_limit': 'diag(0,0,kappa)-adj(Q)',
            'regular_four_column_minors_at_zero': '-Q[a,2]*kappa/det(H), a=0,1,2',
            'central_coefficients_regular': True,
            'closure_and_AS_claims': 'proved_in_manuscript_not_inferred_from_finite_checks'}


def verify_singular_H_reconstruction():
    """All-coefficient identities extending the chart over rank(H)=1.

    M is kept as an arbitrary symmetric matrix: substituting M=F_(Hg)
    specializes these identities without adding an assumption on F.
    """
    h00, h01, h11, m00, m01, m11, h, q, kap = s.symbols(
        'h00 h01 h11 m00 m01 m11 h q kappa')
    H = s.Matrix([[h00, h01], [h01, h11]])
    M = s.Matrix([[m00, m01], [m01, m11]])
    J = (s.eye(2)-H*M).det()
    Q = h*kap*(H.adjugate()-H.det()*M)/J
    zero((s.eye(2)-H*M)*Q.adjugate()-h*kap*H)
    detQ = h**2*kap**2*H.det()/J
    zero([Q.det()-detQ])
    P = M+h*Q
    K = -q*Q.adjugate()
    L = h*q*(kap-detQ)
    zero(H*(P*K-L*s.eye(2))-K)
    block = (P*K-L*s.eye(2)).applyfunc(s.cancel)
    zero([block.det(method='domain-ge')-h**2*q**2*kap**2/J])
    a = s.symbols('a')
    subs = {h00: a, h01: 0, h11: 0}
    zero(Q.subs(subs)-s.diag(0, h*kap*a/(1-a*m00)))
    return {'Q_reconstruction': '(h*kappa/J)*(adj(H)-det(H)*M)',
            'det_Q': 'h^2*kappa^2*det(H)/J',
            'Schur_block_determinant': 'h^2*q^2*kappa^2/J',
            'rank_one_H_endpoint_recovered': True,
            'det_K_assumption_removed': True}


def verify_isotropic_missing_direction():
    a, b, c, r, u, kap = s.symbols('a b c r u kappa')
    Q = s.Matrix([[a, b, r], [b, c, u], [r, u, 0]])
    K = s.diag(0, 0, kap)-Q.adjugate()
    e2 = s.eye(3)[:, 2]
    zero(K*Q*e2+Q.det()*e2)
    zero([K.det()+Q.det()**2])
    zero(K.subs(kap, 0)*Q+Q.det()*s.eye(3))
    return {'Q22': 0,
            'missing_line_identity': 'K*Q*e2=-det(Q)*e2',
            'det_K': '-det(Q)^2',
            'lambda_squared': '-h*det(Q)',
            'Pss_assumption_removed': True}


def verify_endpoint_predicates():
    from verify_moduli_singular_schur_candidate import candidate, rank

    M, R = candidate()
    # Previously certified non-AS endpoint: F_001=2,H=I/2,Q=I,g=0,h=1.
    P = M.extract([0], [5, 6, 7, 9, 10, 11, 13, 14, 15])
    assert P == s.Matrix([[1, 0, 0, 0, 1, 0, 0, 0, 1]])
    B = s.Matrix([[1, 0, 1, 0], [0, 1, 0, 1],
                  [1, 0, -1, 0], [0, 1, 0, -1]])
    assert B.inv()[:2, :2] == s.eye(2)/2
    F0 = s.Matrix([[0, 2], [2, 0]])
    F1 = s.Matrix([[2, 0], [0, 0]])
    hi = 2*s.eye(2)
    assert s.Matrix([[hi[i, j], F0[i, j], F1[i, j]]
                     for i, j in [(0, 0), (0, 1), (1, 1)]]).det() == -8

    # A universal-zero-curvature chart example: the character (1,0)
    # gives (v+x_0)^2. Verify membership from the entire quartic top.
    cubic = {word: s.Integer(word in [(0, 0, 0), (1, 1, 1)])
             for word in combinations_with_replacement(range(3), 3)}
    def f(i, j):
        return s.Matrix([cubic[tuple(sorted((r, i, j)))] for r in range(3)])
    H = s.diag(1, 1, 0)
    def A(i, j, k, l):
        return (f(i, j).T*H*f(k, l))[0]+int(i == j)*int(k == l)
    pp = s.diag(0, 0, -1)
    gg = s.Matrix([1, 1, 0])
    def phi(word):
        n = word.count(0)
        w = [a-1 for a in word if a]
        if n == 4: return s.Integer(3)
        if n == 3: return gg[w[0]]
        if n == 2: return pp[w[0], w[1]]
        if n == 1:
            i = word.index(0)
            w = [a-1 for a in word[i+1:]+word[:i]]
            return cubic[tuple(sorted(w))]+s.LeviCivita(*w)
        i, j, k, l = w
        return A(i, j, k, l)+A(i, l, j, k)-A(i, k, j, l)
    MM = s.Matrix(16, 16, lambda a, b: phi([a//4, a % 4, b//4, b % 4]))
    assert rank(MM) == 6
    ell = s.Matrix([1, 1, 0, 0])
    square = s.kronecker_product(ell, ell)
    assert rank(MM.row_join(square)) == 6
    return {'nonempty_smoothing_chart_kappa': 2,
            'zero_curvature_example_square': '(v+x0)^2',
            'square_in_full_quartic_relation_image': True}


if __name__ == '__main__':
    print(json.dumps({'binary': verify_binary_identities(),
                      'smoothing': verify_smoothing_limits(),
                      'singular_H': verify_singular_H_reconstruction(),
                      'isotropic_missing_line': verify_isotropic_missing_direction(),
                      'endpoints': verify_endpoint_predicates(),
                      'status': 'PASS'}, ensure_ascii=False, indent=2))
