#!/usr/bin/env python3
"""Exact linear coefficient cover for the semisimple (1,3) cyclic stratum.

The nonlinear rank-six and symmetric-surjectivity hypotheses are imposed in
the manuscript, not inferred by this linear calculation.  This checks the
42-parameter tensor template and the mixed-block identity used in the proof.
Dependencies: Python 3 and SymPy; no external inputs.
"""
from itertools import combinations_with_replacement, product
import json
import sympy as s
from sympy.polys.matrices import DomainMatrix


def rotations(w):
    return [w[j:] + w[:j] for j in range(4)]


def rank(m):
    return DomainMatrix.from_Matrix(m).convert_to(s.QQ).rank()


def main():
    words = list(product(range(4), repeat=4))
    orbits = sorted({min(rotations(w)) for w in words})
    index = {w: j for j, w in enumerate(orbits)}
    assert len(orbits) == 70

    def coordinate(w):
        v = s.zeros(1, 70)
        v[0, index[min(rotations(tuple(w)))]] = 1
        return v

    constraints = []
    for i, a, b in product(range(1, 4), range(4), range(4)):
        constraints.append(coordinate((0, i, a, b)) - coordinate((i, 0, a, b)))
    for w in product(range(1, 4), repeat=4):
        constraints.append(coordinate(w) - coordinate(w[::-1]))
    equations = s.Matrix.vstack(*constraints)
    assert rank(equations) == 28

    pairs = list(combinations_with_replacement(range(3), 2))
    triples = list(combinations_with_replacement(range(3), 3))
    pair_index = {p: j for j, p in enumerate(pairs)}
    a_indices = list(combinations_with_replacement(range(6), 2))
    params = s.symbols('d g0:3 p0:6 f0:10 lam a0:21')
    assert len(params) == 42
    d, g, p, f, lam, aa = params[0], params[1:4], params[4:10], params[10:20], params[20], params[21:]
    amap = dict(zip(a_indices, aa))
    fmap = dict(zip(triples, f))

    def pair(i, j):
        return pair_index[tuple(sorted((i, j)))]

    def A(i, j, k, l):
        return amap[tuple(sorted((pair(i, j), pair(k, l))))]

    def phi(w):
        count = w.count(0)
        if count == 4:
            return d
        horizontal = [v - 1 for v in w if v]
        if count == 3:
            return g[horizontal[0]]
        if count == 2:
            return p[pair(*horizontal)]
        if count == 1:
            j = w.index(0)
            h = [v - 1 for v in w[j + 1:] + w[:j]]
            return fmap[tuple(sorted(h))] + lam * s.LeviCivita(*h)
        i, j, k, l = horizontal
        return A(i, j, k, l) + A(i, l, j, k) - A(i, k, j, l)

    values = [s.expand(phi(w)) for w in orbits]
    template = s.Matrix(values).jacobian(params)
    assert rank(template) == 42
    assert equations * template == s.zeros(equations.rows, 42)
    for w in words:
        assert all(s.expand(phi(w) - phi(r)) == 0 for r in rotations(w))
    for i, j, k, l in product(range(3), repeat=4):
        w = (i+1, j+1, k+1, l+1)
        averaged = sum(phi(q) for q in [w, (j+1, i+1, k+1, l+1),
                    (i+1, j+1, l+1, k+1), (j+1, i+1, l+1, k+1)]) / 4
        assert s.expand(averaged - A(i, j, k, l)) == 0

    # For a trace-free diagonal representative with spectrum (3,-1,-1,-1),
    # the odd tensor is (T1-T2+T3-T4)vol.  No normalization is needed here.
    eigenvalues = (3, -1, -1, -1)
    def odd(w):
        i, j, k, l = w
        return (eigenvalues[i]-eigenvalues[j]+eigenvalues[k]-eigenvalues[l]) * s.LeviCivita(*w)
    for i, a, b in product(range(1, 4), range(4), range(4)):
        mixed = odd((0,i,a,b)) + odd((0,i,b,a)) - odd((i,0,a,b)) - odd((i,0,b,a))
        assert mixed == 0
    assert all(odd(w) == 0 for w in product(range(1, 4), repeat=4))
    print(json.dumps({
        'status': 'PASS', 'field': 'Q', 'cyclic_quartic_dimension': 70,
        'central_line_and_horizontal_reversal_constraints_rank': 28,
        'coefficient_template_dimension': 42,
        'parameters': {'d': 1, 'g': 3, 'P': 6, 'F': 10, 'lambda': 1, 'A': 21},
        'template_is_full_linear_kernel': True,
        'semisimple_odd_mixed_commutator_identity': True,
        'scope': 'Exact linear identities only. Nonlinear rank-six, c(R)=0, AS and containment statements require the manuscript proofs.'
    }, indent=2))


if __name__ == '__main__':
    main()
