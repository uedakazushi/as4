"""Quarter resonances and the cubic-resonance differential Ore component."""
from itertools import combinations
from math import gcd

import sympy as sp
from flint import fmpz_mat

from verify_moduli_cy_external_components import check_tangent
from verify_semisimple_direct321_bounded_spectra import (
    galois_rep, koszul_positive, quadratic_characters, supported_orbits,
)


def quarter_spectra():
    multiplicities = (2, 1, 1)
    expected = {
        4: {(0, 1, 2), (1, 0, 3), (1, 2, 3), (2, 0, 1)},
        8: {(1, 3, 5), (1, 3, 7), (1, 5, 7)},
        16: {(1, 5, 9), (1, 5, 13), (1, 9, 13)},
    }
    for q, reference in expected.items():
        representatives = {
            galois_rep(multiplicities, q, (a, b, c))
            for a in range(q) for b, c in combinations(range(q), 2)
            if a not in (b, c) and gcd(q, a, b, c) == 1
            and 4*(a-b) % q == 4*(b-c) % q == 0
        }
        survivors = set()
        for eigenvalues in representatives:
            for relations in quadratic_characters(multiplicities, q, eigenvalues):
                if not koszul_positive(multiplicities, q, eigenvalues, relations):
                    continue
                support = supported_orbits(multiplicities, q, eigenvalues, relations)
                rows = sorted({orbit[0] for orbit in support})
                if rows and fmpz_mat(rows).rank() == 3:
                    survivors.add(eigenvalues)
        assert survivors == reference
    print('Full three-plane support at projective order four: 4, 3, 3 Galois classes.')


def cubic_resonance():
    # Coordinates a,u,b,c and the commuting rank-one shear and cyclic markings.
    A, B, F, G, H = sp.symbols('A B F G H')
    omega = (-1+sp.sqrt(-3))/2
    base = sp.zeros(16, 6)
    for col, (i, j) in enumerate([(2, 3), (3, 0), (0, 2), (1, 0), (1, 2), (1, 3)]):
        base[4*i+j, col], base[4*j+i, col] = 1, -1
    # Subtract the three values of the divergence-free quadratic derivation.
    base[0, 3], base[11, 3] = -A, -F
    base[2, 4], base[15, 4] = -B, -G
    base[3, 5], base[10, 5] = 2*A+B, -H
    inverse_mark = sp.diag(1, 1, omega**2, omega)
    inverse_mark[0, 1] = -sp.Rational(1, 4)
    relations = sp.kronecker_product(sp.eye(4), inverse_mark)*base
    point = {A: 2, B: 3, F: 5, G: 7, H: 11}
    check_tangent('cubic resonance', relations, point, (44, 43, 14, 5, 17),
                  field=sp.QQ.algebraic_field(omega))


if __name__ == '__main__':
    quarter_spectra()
    cubic_resonance()
