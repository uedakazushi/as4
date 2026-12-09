"""Rule out a missing directed triangle by testing the two three-by-three diagonal blocks."""
from functools import lru_cache
from itertools import combinations, permutations

import sympy as sp
from flint import fmpq_mpoly, fmpq_mpoly_ctx
from verify_scalar_minus_zero_simple_four_binary_projection import encode, singular
from verify_scalar_minus_zero_simple_one_binary import (
    ARROWS, OPEN, Q, U, W, Z, arrow, arrow_supports, native_blocks, spectral_terms, spectrum,
)


def diagonal_minors(graph, normalized):
    inner = tuple(permutations((1, 2, 3), 2))
    free = [arrow(e) for e in inner if e in graph and e not in normalized]
    names = (Z, W, *Q, *free)
    _, gram, mixed, curve = native_blocks((0, 1, Z, W))
    fixed = {arrow(e): int(e in normalized) for e in inner if e not in graph or e in normalized}
    core = gram.xreplace(fixed)*mixed.inv().T*curve.xreplace(fixed)-mixed
    # The diagonal blocks are homogeneous in the six internal arrows and q.
    # Torus rank two and one common scale normalize the three chosen arrows.
    normalizing_matrix = sp.Matrix([[int(1 == i)-int(1 == j), int(2 == i)-int(2 == j), 1]
                                    for i, j in sorted(normalized)])
    assert normalizing_matrix.det() != 0
    ring = fmpq_mpoly_ctx.get(tuple(map(str, names)))

    def poly(value):
        return fmpq_mpoly(encode(value), ring)

    nonzero = list(OPEN)+free
    sides = []
    for edges, arrows in (((0, 1, 2), [arrow((0, j)) for j in (1, 2, 3)]),
                          ((3, 4, 5), [arrow((j, 0)) for j in (1, 2, 3)])):
        fixed_binary = {}
        extra_variables = []
        diagonals = []
        for i in edges:
            eq = sp.Poly(core[i, i], U[i])
            linear, constant = sp.factor(eq.nth(1)), sp.factor(eq.nth(0))
            active = [v for v in arrows if constant.has(v)]
            if len(active) != 1:
                extra_variables.append(U[i])
                diagonals.append((i, i))
                continue
            single, = active
            factor = sp.cancel(constant/single)
            assert not (factor.free_symbols-set(names))
            for part in sp.fraction(factor):
                assert all(any(sp.cancel(v/divisor).is_number for v in [*OPEN, *free])
                           for divisor, _ in sp.factor_list(part)[1])
            fixed_binary[U[i]] = -constant/linear
            nonzero.append(sp.cancel(linear).as_numer_denom()[0])
        rows = []
        variables = arrows+extra_variables
        for i, j in diagonals+list(permutations(edges, 2)):
            eq = sp.Poly(core[i, j].xreplace(fixed_binary), *variables)
            assert all(sum(powers) == 1 for powers, _ in eq.terms())
            coeffs = [sp.factor(eq.coeff_monomial(v)) for v in variables]
            den = sp.lcm_list([sp.denom(c) for c in coeffs])
            rows.append([poly(sp.cancel(c*den)) for c in coeffs])
        sides.append(rows)

    divisor = ring.constant(1)
    for v in nonzero:
        divisor *= poly(v)
    minors = []
    for rows in sides:
        size = len(rows[0])
        for square in combinations(rows, size):
            @lru_cache(None)
            def determinant(columns):
                if not columns:
                    return ring.constant(1)
                i = len(columns)-1
                return sum(((-1)**(i+k)*square[i][j]*determinant(columns[:k]+columns[k+1:])
                            for k, j in enumerate(columns) if square[i][j]), ring.constant(0))
            h = determinant(tuple(range(size)))
            if not h:
                continue
            while not (d := h.gcd(divisor)).is_constant():
                h = h/d
            h = h/h.leading_coefficient()
            if h not in minors:
                minors.append(h)
    return minors, nonzero, names


def cycle_conditions():
    _, units, group, equations = spectrum(False)
    graph = arrow_supports(63, spectral_terms(equations, units), group)[55]
    assert set(ARROWS)-set(graph) == {(1, 3), (2, 1), (3, 2)}
    minors, nonzero, _ = diagonal_minors(graph, {(1, 2), (2, 3), (3, 1)})
    assert len(minors) == 40 and len(nonzero) == 14
    return minors, nonzero


def check():
    minors, units = cycle_conditions()
    source = ('LIB "elim.lib";LIB "modstd.lib";ring R=0,(q0,q1,q2,z,w),dp;ideal J='+
              ','.join(map(str, minors))+';ideal T=modStd(J,1);ideal G=std(sat(T,ideal('+
              '*'.join('('+encode(v)+')' for v in units)+'))[1]);print("RESULT");print(reduce(1,G));')
    assert singular(source) == '0'
    print('PASS: the six-edge nine-arrow directed-triangle chart has no flat points.')


if __name__ == '__main__':
    check()
