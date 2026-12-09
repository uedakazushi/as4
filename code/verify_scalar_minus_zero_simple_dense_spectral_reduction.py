"""Eliminate dense graph charts and bound the five-edge exceptional spectral set."""

import sympy as sp
from flint import nmod_mat
from verify_scalar_minus_zero_simple_four_binary_projection import (
    component, mod41, projection, spectral_annihilator,
)
from verify_scalar_minus_zero_simple_five_six_binary import check_native
from verify_scalar_minus_zero_simple_four_binary_supports import slim_unit
from verify_scalar_minus_zero_simple_one_binary import (
    EDGES, Q, W, Z, arrow_supports, normalized_system, spectral_terms, spectrum,
)

NATIVE = {
    31: {False: (114, 120, 140, 143), True: (122, 123, 125, 135, 141, 144)},
    63: {False: (53, 54, 56, 63), True: (48, 50, 60)},
}
PERMUTED = {31: {129: ((2, 3, 1, 0), False)}, 63: {49: ((2, 3, 1, 0), False), 64: ((1, 2, 3, 0), False)}}
REMAINING = {31: {137, 139, 142, 145, 146, 147, 148, 149, 150, 151}, 63: {55, 61, 62, 65, 66}}


def check_charts():
    roots, units, group, equations = spectrum(False)
    terms = spectral_terms(equations, units)
    for mask, start, end in ((31, 111, 152), (63, 47, 67)):
        graphs = arrow_supports(mask, terms, group)
        assert [i for i, gr in enumerate(graphs) if len(gr) >= 9] == list(range(start, end))
        for i in range(start, end):
            gr = graphs[i]
            if i in REMAINING[mask]:
                if mask == 31:
                    assert len(gr) >= 10
                    assert {(2, 0), (3, 1)} <= set(gr) or {(2, 1), (3, 0)} <= set(gr)
                continue
            if i in PERMUTED[mask]:
                p, binary = PERMUTED[mask][i]
                new_mask = sum(1 << EDGES.index(tuple(sorted((p[a], p[b]))))
                               for j, (a, b) in enumerate(EDGES) if mask >> j & 1)
                check_native(roots, new_mask, tuple(sorted((p[a], p[b]) for a, b in gr)), binary, True)
                continue
            if any(i in cases for cases in NATIVE[mask].values()):
                check_native(roots, mask, gr, i in NATIVE[mask][True], True)
                continue
            free, polys = normalized_system(equations, units, mask, gr, True)
            nonzero = free+sorted(units, key=str)
            inverse = sp.symbols(f'a0:{len(nonzero)}')
            slim_unit(free+list(Q)+[Z, W]+list(inverse), polys+[a*b-1 for a, b in zip(inverse, nonzero)])
        print(f'Checked dense graph charts for mask {mask}', flush=True)


def five_edge_curve():
    rows, ncols = component(31, ('t20', 't20', 't31'), 5)
    assert (len(rows), ncols) == (137, 90)
    f = spectral_annihilator(rows, ncols)
    assert f == projection(30) and f.total_degree() == 18
    assert [(h.total_degree(), n) for h, n in f.factor()[1]] == [(18, 1)]
    assert not mod41(f(3, 25)) and all(int(c.denominator) % 41 for _, c in f.terms())
    return f


def spectral_minor():
    rows, ncols = component(31, ('u12', 'u12', 't31'), 5)
    assert (len(rows), ncols) == (285, 195)
    degrees = {c: sp.Poly(c, Z, W).total_degree() for row in rows for c in row.values()}
    row_degrees = [max(degrees[c] for c in row.values()) for row in rows]
    order = sorted(range(len(rows)), key=row_degrees.__getitem__)
    transposed = nmod_mat(ncols, len(rows), 41)
    for j, i in enumerate(order):
        for k, c in rows[i].items():
            transposed[k, j] = int(c.subs({Z: 3, W: 25})) % 41
    echelon, rank = transposed.rref()
    assert rank == ncols
    pivot_rows = [order[next(j for j in range(len(rows)) if echelon[i, j])] for i in range(rank)]
    assert sum(row_degrees[i] for i in pivot_rows) == 857


if __name__ == '__main__':
    check_charts()
    five_edge_curve()
    spectral_minor()
    print('PASS: dense chart exclusions and the finite five-edge spectral set of degree at most 15426.')
