"""Exact four-line support tests with separate inverses for the spectral differences."""
from itertools import combinations

import sympy as sp
from verify_scalar_minus_zero_simple_four_binary_supports import slim_check, slim_unit
from verify_scalar_minus_zero_simple_one_binary import (
    ARROWS, EDGES, Q, U, W, Z, arrow, arrow_supports, forest, native_blocks,
    normalized_system, spectral_terms, spectrum,
)

COUNTS = {True: {31: 152, 47: 281, 63: 161}, False: {31: 152, 63: 67}}
CENTER_NATIVE = {31: {148, 150, 151}, 47: {269, 275, 276, 277, 280}, 63: {157, 158}}
NONCENTRAL_NATIVE = {31: {39, 74, 79, 87, 99}, 63: {6, 12, 27, 30, 31, 32, 33, 35}}


def check_native(roots, mask, graph, binary_first=True, separate=True, forest_targets=None):
    _, gram, mixed, curve = native_blocks(roots)
    fixed = {arrow(e): 0 for e in ARROWS if e not in graph}
    fixed.update({v: 0 for i, v in enumerate(U) if not mask >> i & 1})
    active = [(v, [1 if j in e else -1 for j in range(4)])
              for e, v in zip(EDGES, U) if v not in fixed]
    active.extend((arrow((a, b)), [int(j == a)-int(j == b) for j in range(4)]) for a, b in graph)
    if binary_first:
        independent = []
        for var, weight in active:
            if len(independent) < 3 and sp.Matrix(independent+[weight]).rank() > len(independent):
                independent.append(weight)
                fixed[var] = 1
    else:
        fixed.update({arrow(e): 1 for e in forest(graph)})
    free = [v for v, weight in active if v not in fixed]
    central = roots[-1] == 1-Z
    differences = [Z, Z-1, 2*Z-1] if central else [Z, W, Z-1, W-1, W-Z]
    inverses = sp.symbols(f'd0:{len(differences)}')

    def inverse_entry(value):
        if not value.free_symbols:
            return value
        return next(b*sp.cancel(value*a) for a, b in zip(differences, inverses)
                    if sp.cancel(value*a) in (-1, 1))

    block = mixed.inv().T.applyfunc(inverse_entry)
    eqs = list(dict.fromkeys(sp.expand(f) for f in gram.xreplace(fixed)*block*curve.xreplace(fixed)-mixed if f != 0))
    eqs.extend(a*b-1 for a, b in zip(differences, inverses))
    factors = free if central else free+[W+Z-1, W-Z-1, W-Z+1]
    vs = free+list(Q)+([Z] if central else [Z, W])+list(inverses)
    if separate:
        iv = sp.symbols(f'a0:{len(factors)}')
        vs.extend(iv)
        eqs.extend(a*b-1 for a, b in zip(iv, factors))
    else:
        iv = sp.Symbol('iv')
        vs.append(iv)
        eqs.append(iv*sp.prod(factors)-1)
    if forest_targets is None:
        slim_unit(vs, eqs)
        return
    multipliers = [sp.S.One] + [arrow((0, i)) for i in (1, 2, 3)]
    renormalized = {u: u*multipliers[i]*multipliers[j]/sp.prod(multipliers[k] for k in range(4) if k not in (i, j))
                    for u, (i, j) in zip(U, EDGES)}
    renormalized.update({arrow((i, j)): arrow((i, j))*multipliers[i]/multipliers[j] for i, j in graph})
    checks = [sp.cancel(f.xreplace(renormalized).xreplace(fixed)).as_numer_denom()[0] for f in forest_targets]
    slim_check(vs, eqs, checks)


def four_edge_refinements():
    roots, units, group, equations = spectrum(False)
    terms = spectral_terms(equations, units)
    for mask, cases in {15: (62, 70, 71, 73, 74, 75), 30: (45,)}.items():
        graphs = arrow_supports(mask, terms, group)
        for index in cases:
            check_native(roots, mask, graphs[index], binary_first=index in (71, 75), separate=index != 45)


def supports(central):
    roots, units, group, eqs = spectrum(central)
    terms = spectral_terms(eqs, units)
    for n in (5, 6):
        masks = {min(sum(1 << EDGES.index(tuple(sorted((p[a], p[b])))) for a, b in ed)
                     for p in group) for ed in combinations(EDGES, n)}
        assert masks == {mask for mask in COUNTS[central] if mask.bit_count() == n}
    for mask, count in COUNTS[central].items():
        graphs = arrow_supports(mask, terms, group)
        assert len(graphs) == count
        for index, graph in enumerate(graphs):
            if central and mask == 63 and index in (148, 160):
                assert len(graph) in (10, 12)
                continue
            if not central:
                if len(graph) > 8:
                    continue
                if mask == 31 and index in (6, 73):
                    paired = ((0, 1), (1, 0), (2, 3), (3, 2))
                    cross = ((0, 2), (0, 3), (1, 2), (1, 3))
                    assert graph == (paired if index == 6 else tuple(sorted(paired+cross)))
                    continue
            special = CENTER_NATIVE if central else NONCENTRAL_NATIVE
            if index in special[mask]:
                check_native(roots, mask, graph)
                continue
            free, ps = normalized_system(eqs, units, mask, graph, False)
            if ps == [1]:
                continue
            iv = sp.Symbol('iv')
            slim_unit(free+list(Q)+([Z] if central else [Z, W])+[iv],
                      ps+[iv*sp.prod(units)*sp.prod(free)-1])
        print(f'CHECKED central={central}, mask={mask}', flush=True)


if __name__ == '__main__':
    four_edge_refinements()
    supports(False)
    supports(True)
    print('PASS: four-edge refinements and five- and six-edge support tests')
