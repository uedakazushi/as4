"""Exact tangent and all-parameter specialization checks for two CY Segre projections.

The all-coefficient AS and isomorphism inputs are (SRT1--4) and (SRQ1--5).
This verifier reads no external files and writes no certificates.
"""
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from moduli_tangent import build_tangent_data, relation_matrix


def relations(h, ell, m, k, z, e=1):
    """e=1 gives SRQ1, e=0 gives SRT1 with k=beta."""
    return relation_matrix([
        {(0, 0): 1, (1, 2): 2*z, (2, 1): -2*z, (1, 3): 4, (3, 1): -4,
         (2, 3): 4*k*e, (3, 2): -4*k*e},
        {(0, 1): 1-4*h, (1, 0): 1+4*h, (0, 2): -4*m, (2, 0): 4*m},
        {(0, 2): 1-4*h, (2, 0): 1+4*h, (0, 1): -4*ell, (1, 0): 4*ell},
        {(1, 2): 1, (2, 1): 1},
        {(1, 3): k, (3, 1): -k, (2, 3): 1, (3, 2): -1},
        {(3, 3): 1, (1, 1): 1, (2, 2): e},
    ])


def symbolic():
    h, ell, m, beta, z, t = sp.symbols('h ell m beta z t')
    arc = relations(h, ell, m, beta, z, t**2)
    regular = relations(h, t*ell, m/t, beta*t, z/t)
    basis = sp.diag(1, 1, t, 1)
    expected = arc * sp.diag(1, 1, t, t, t, 1)
    assert (sp.kronecker_product(basis, basis)*regular - expected).applyfunc(sp.cancel).is_zero_matrix
    assert arc.subs(t, 0) == relations(h, ell, m, beta, z, 0)
    # A generic projective automorphism negates a. Its twist exchanges h signs.
    involution = sp.diag(-1, 1, 1, 1)
    scale = sp.diag(sp.I, 1, 1, 1)
    target = relations(-h, -ell, -m, beta, z)
    twisted = sp.kronecker_product(scale, scale*involution)*relations(h, ell, m, beta, z)
    # For h=±i/4 the two middle relations are proportional after the sign change.
    for root in (sp.I/4, -sp.I/4):
        point = {h: root, ell: 0, m: 0}
        ratio = sp.cancel(sp.I*(1-4*root)/(1+4*root))
        assert (twisted.subs(point)-target.subs(point)*sp.diag(1, ratio, ratio, 1, 1, 1)).applyfunc(sp.cancel).is_zero_matrix


def tangent():
    ell, k, z = sp.symbols('ell k z')
    for h in (0, sp.I/4, -sp.I/4):
        field = sp.QQ.algebraic_field(sp.I) if h else sp.QQ
        parameters = (k, z) if h else (ell, k, z)
        coefficient = relations(h, 0, 0, k, z) if h else relations(0, ell, -1/(16*ell), k, z)
        point = {ell: 2, k: 3, z: 5}
        data = build_tangent_data(coefficient.subs(point),
                                  [coefficient.diff(x).subs(point) for x in parameters],
                                  coefficient_domain=field)
        saturated = data['orbit'].row_join(data['parameters'])
        def rank(matrix):
            return DomainMatrix.from_Matrix(matrix).convert_to(field).rank()
        ranks = tuple(map(rank, [data['mu'], data['theta'], data['orbit'], data['parameters'], saturated]))
        assert ranks == ((44, 43, 15, 2, 17) if h else (44, 41, 15, 3, 18))
        assert rank(data['theta'] * saturated) == 0
        print('h =', h, 'ranks', ranks)


if __name__ == '__main__':
    symbolic()
    tangent()
    print('PASS: SRT to SRQ specialization, sign twist, and three exact tangents.')
