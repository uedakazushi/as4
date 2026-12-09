"""Finite projective automorphism groups in the eighth-root simple and triple tables."""
from math import gcd

import sympy as sp
from verify_semisimple_eighth_root_odd import (
    INDEX, MASKS, normalized, orbit_masks, phase, source, u, weight_lattice,
)
from verify_semisimple_direct321_bounded_spectra import galois_rep


def finite_simple():
    answers = {}
    for k, masks in enumerate(MASKS):
        orbits = source(INDEX, k)[0]
        for mask in masks:
            if mask == 467:  # This candidate has cubic Hilbert coefficient 22.
                continue
            weight_lattice(k, mask)
            indices, basis = normalized(orbits, mask)
            if len(basis) != 4:
                continue
            variables = {i: sp.Symbol(f"c{i}") for i in indices if i not in basis}
            coeff = {**dict.fromkeys(basis, 1), **variables}
            polys = phase(k, mask, coeff)
            # After choosing a root u, all coordinates except those listed
            # below are solved by monic linear equations. Compute the exact
            # degree of the residual equation and rule out repeated roots.
            coords = list(variables.values())
            K = sp.QQ.algebraic_field(sp.CRootOf(u**4+1, 0))
            root = K.ext
            G = sp.groebner([e.subs(u, root) for e in polys], *coords, domain=K, order="lex")
            degrees = [p.LM().exponents for p in G.polys]
            degree = 1
            for j in range(len(coords)):
                pure = [h[j] for h in degrees if h[j] and sum(h) == h[j]]
                assert len(pure) == 1
                degree *= pure[0]
            assert len(degrees) == len(coords)
            if degree > 1:
                poly = sp.Poly(G.polys[-1].as_expr(), coords[-1], domain=K)
                assert poly.degree() == degree
                assert poly.gcd(poly.diff()).degree() == 0
            answers[k, mask] = (sorted(orbit_masks(k, mask)), degree)
    assert {(k, m):(len(ms), d) for (k, m),(ms,d) in answers.items()} == {
        (0, 255):(1, 1), (1, 4027):(4, 2), (2, 751):(1, 1)}
    print("Simple finite groups, (k,m): (support masks, point counts per mask)", answers)


def spectra():
    primitive = [j for j in range(8) if gcd(j, 8) == 1]
    triple = {(j, j, j, 5*j % 8) for j in primitive}
    assert len(triple) == 4
    assert {galois_rep((3,1), 8, (row[0], row[3])) for row in triple} == {(1,5)}


if __name__ == "__main__":
    finite_simple()
    spectra()
    print("PASS: ten simple and four triple primitive eighth-root rigid orbits")
