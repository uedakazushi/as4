#!/usr/bin/env python3
"""Exact tensor and finite-orbit controls for all quantum-base unipotent lifts.

Exhaustivity of the normal subspaces, conjugacy and centralizers is proved
in QUANTUM_UNIPOTENT_LIFTS.tex; these controls do not replace that proof.
"""
import argparse
import hashlib
from itertools import combinations, permutations, product
import json
from pathlib import Path
import time

import sympy as s
from verify_scalar_quantum import relations, parameters, blocks, compatible

ROOT = Path(__file__).resolve().parents[1]
CERTIFICATE = ROOT/'certificates/quantum_unipotent_lifts.json'


def partitions(n, bound=None):
    if n == 0:
        yield ()
    else:
        for a in range(min(n, bound or n), 0, -1):
            for rest in partitions(n-a, a):
                yield (a,)+rest


def set_partitions(n):
    def extend(current, i):
        if i == n:
            yield tuple(tuple(block) for block in current)
            return
        for j in range(len(current)):
            new = [list(b) for b in current]
            new[j].append(i)
            yield from extend(new, i+1)
        yield from extend(current+[[i]], i+1)
    yield from extend([], 0)


def quantum_matrix(classes):
    q = s.ones(4)
    for r, t in combinations(range(len(classes)), 2):
        p = s.Symbol('p'+str(r)+str(t), nonzero=True)
        for i in classes[r]:
            for j in classes[t]:
                q[i, j], q[j, i] = p, 1/p
    return q


def nilpotent(classes, types):
    n = s.zeros(4)
    for indices, partition in zip(classes, types):
        offset = 0
        for size in partition:
            for j in range(size-1):
                n[indices[offset+j], indices[offset+j+1]] = 1
            offset += size
        assert offset == len(indices)
    return n


def top(q):
    result = {}
    for word in permutations(range(4)):
        c = s.S.One
        for i, j in combinations(range(4), 2):
            if word[i] > word[j]:
                c *= -q[word[j], word[i]]
        result[word] = s.cancel(c)
    return result


def tensor_apply(matrices, vector):
    result = {}
    for word, c in vector.items():
        choices = [[(i, m[i, j]) for i in range(4) if m[i, j] != 0]
                   for m, j in zip(matrices, word)]
        for images in product(*choices):
            out = tuple(i for i, value in images)
            coefficient = c*s.prod(value for i, value in images)
            result[out] = result.get(out, 0)+coefficient
    return {w: s.cancel(c) for w, c in result.items() if s.cancel(c) != 0}


def in_relation_space(q, matrix):
    for i in range(4):
        assert all(s.cancel(c) == 0 for c in matrix[5*i, :])
    for i, j in combinations(range(4), 2):
        assert all(s.cancel(c) == 0 for c in matrix[4*i+j, :]+matrix[4*j+i, :]/q[i, j])


def block_permutations(q, classes):
    lookup = {i: r for r, indices in enumerate(classes) for i in indices}
    result = set()
    for sigma in compatible(q):
        induced = tuple(lookup[sigma[indices[0]]] for indices in classes)
        assert all({lookup[sigma[i]] for i in indices} == {induced[r]} for r, indices in enumerate(classes))
        result.add(induced)
    return sorted(result)


def orbit(types, gamma):
    result = set()
    for sigma in gamma:
        out = [None]*len(types)
        for r, partition in enumerate(types):
            out[sigma[r]] = partition
        result.add(tuple(out))
    return result


def verify(write=False):
    start = time.monotonic()
    identity = s.eye(4)
    families, cases = list(set_partitions(4)), []
    assert len(families) == 15
    for classes in families:
        q = quantum_matrix(classes)
        rb, wb = relations(q), top(q)
        sq = s.diag(*(s.prod(q[j, i] for j in range(4)) for i in range(4)))
        for types in product(*(list(partitions(len(c))) for c in classes)):
            n = nilpotent(classes, types)
            g = identity+n
            h = identity+n/4-3*n**2/32+7*n**3/128
            hi = identity-n/4+5*n**2/32-15*n**3/128
            assert h**4 == g and h*hi == identity and n**4 == s.zeros(4)
            assert g*sq == sq*g
            in_relation_space(q, s.kronecker_product(h, h)*rb)
            assert tensor_apply([h]*4, wb) == wb
            wa = tensor_apply([h**3, h**2, h, identity], wb)
            rotated = {w[-1:]+w[:-1]: c for w, c in wa.items()}
            action = tensor_apply([sq*g, identity, identity, identity], rotated)
            assert all(s.cancel(action.get(w, 0)+wa.get(w, 0)) == 0 for w in set(action) | set(wa))
            fa = s.Matrix(16, 16, lambda i, j: wa.get((i//4, i % 4, j//4, j % 4), 0))
            in_relation_space(q, s.kronecker_product(identity, h)*fa)
            ra = s.kronecker_product(identity, hi)*rb
            assert s.kronecker_product(identity, h)*ra == rb
            cases.append({'classes': [list(c) for c in classes], 'partitions': [list(p) for p in types]})
    assert len(cases) == 42
    centralizers = []
    for dimension in range(1, 5):
        for partition in partitions(dimension):
            n = s.zeros(dimension)
            offset = 0
            for size in partition:
                for j in range(size-1):
                    n[offset+j, offset+j+1] = 1
                offset += size
            variables = s.symbols('z:'+str(dimension**2))
            x = s.Matrix(dimension, dimension, variables)
            matrix, _ = s.linear_eq_to_matrix(list(x*n-n*x), variables)
            actual = dimension**2-matrix.rank()
            expected = sum(min(a, b) for a in partition for b in partition)
            assert actual == expected
            centralizers.append({'partition': list(partition), 'dimension': actual})
    assert len(centralizers) == 11
    scalar_cases = [('four', 1, 1, 5), ('three_one_minus', -1, 1, 3),
                    ('three_one_i', s.I, 1, 3), ('two_two_swap', 1, -1, 3),
                    ('two_two_ordered', -1, s.I, 4), ('two_one_one', 1, 2, 2),
                    ('two_one_one_i', s.I, 2, 2),
                    ('two_one_one_extra', s.I, (1+s.I)/s.sqrt(2), 2)]
    counts = []
    for name, rho, cross, expected in scalar_cases:
        q = parameters(1, cross, cross, rho)
        classes = blocks(q)
        gamma = block_permutations(q, classes)
        todo = set(product(*(list(partitions(len(c))) for c in classes)))
        all_orbits = []
        while todo:
            representative = min(todo)
            current = orbit(representative, gamma)
            assert current <= todo
            todo -= current
            all_orbits.append(current)
        assert len(all_orbits) == expected, (name, len(all_orbits), expected)
        component_orders = []
        for current in all_orbits:
            representative = min(current)
            g = identity+nilpotent(classes, representative)
            stabilizer = 0
            for sigma in gamma:
                pmat = s.zeros(4)
                for r, indices in enumerate(classes):
                    for a, i in enumerate(indices):
                        pmat[classes[sigma[r]][a], i] = 1
                fixed = all(representative[r] == representative[sigma[r]] for r in range(len(classes)))
                assert (pmat*g == g*pmat) == fixed
                stabilizer += int(fixed)
            component_orders.append(stabilizer)
        counts.append({'case': name, 'rho': str(rho), 'cross': str(cross),
                       'classes': classes, 'effective_permutation_order': len(gamma), 'lift_orbits': expected,
                       'centralizer_component_orders': component_orders})
    q = parameters(-1, -1, -1, -1)
    assert all(len(c) == 1 for c in blocks(q)) and len(compatible(q)) == 24
    q = parameters(1, s.I, s.I, -1)
    classes = blocks(q)
    gamma = block_permutations(q, classes)
    left, right = ((2,), (1, 1)), ((1, 1), (2,))
    assert right not in orbit(left, gamma)
    assert sorted(sum(left, ())) == sorted(sum(right, ())) == [1, 1, 2]
    u, v, p = s.symbols('u v p', nonzero=True)
    t = s.Symbol('t')
    d = s.diag(u, u, v, v)
    jq = s.Matrix([[-1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, s.I], [0, 0, -s.I, 0]])
    jv = s.Matrix([[-1, 0, 0, 0], [1, 1, 0, 0], [0, 0, 0, s.I], [0, 0, -s.I, 0]])
    for j in (jq, jv):
        assert j*j == identity and d*j == j*d
        characteristic = (d*j).charpoly(t).as_expr()
        assert s.expand(characteristic-(t*t-u*u)*(t*t-v*v)) == 0
        assert s.Poly(characteristic, t).coeff_monomial(t**3) == 0
    qn = s.Matrix([[p**2, 0, 0, 0], [0, -p**2, 0, 0],
                   [0, 0, 0, -p**-2], [0, 0, p**-2, 0]])
    vn = s.Matrix([[-p**2, 0, 0, 0], [p**2, p**2, 0, 0],
                   [0, 0, 0, -p**-2], [0, 0, p**-2, 0]])
    qb = s.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 1], [0, 0, s.I, -s.I]])
    vb = s.Matrix([[2, 0, 0, 0], [-1, 1, 0, 0], [0, 0, 1, 1], [0, 0, s.I, -s.I]])
    assert qb.det() and vb.det()
    assert qn*qb == qb*s.diag(p**2, -p**2, -s.I/p**2, s.I/p**2)
    assert vn*vb == vb*s.diag(-p**2, p**2, -s.I/p**2, s.I/p**2)
    paths = ['research/proofs/SCALAR_QUANTUM.tex', 'research/proofs/UNIPOTENT_UNTWIST.tex',
             'research/proofs/Q_ISOMORPHISM.tex', 'research/proofs/Q_AUTOMORPHISMS.tex',
             'research/proofs/V_ISOMORPHISM.tex']
    result = {'status': 'EXACT_QUANTUM_BASE_UNIPOTENT_LIFT_CONTROLS',
              'scope': 'All nonzero quantum q; all unipotent lifts and their graded isomorphisms/centralizers are the written theorem.',
              'pinned_dependencies': {p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
              'all_15_set_partitions_and_42_Jordan_data': cases,
              'symbolic_checks': ['H^4=G', 'inverse H', 'relations preserved', 'top H action one',
                                  'Nakayama S*G right-cyclic tensor', 'right twist relation contraction'],
              'all_11_centralizer_dimensions': centralizers, 'scalar_boundary_orbits': counts,
              'all_distinct_rows_have_only_identity_unipotent': True,
              'same_GL4_Jordan_but_nonisomorphic_pair': {'parameters': ['1', 'I', 'I', '-1'],
                                                        'left': [list(p) for p in left], 'right': [list(p) for p in right]},
              'QV_torus_controls': {'nonidentity_component_characteristic': '(t^2-u^2)(t^2-v^2)',
                                     'cubic_coefficient': 0, 'unipotent_cubic_coefficient_char0': -4,
                                     'constant_diagonalizing_bases_determinants': [str(qb.det()), str(vb.det())]},
              'limits': ['Exhaustivity and centralizer group structure are proved in the text.',
                         'No claim that every semisimple base is quantum; full AS4 classification remains open.']}
    if write:
        CERTIFICATE.write_text(json.dumps(result, ensure_ascii=False, indent=2)+'\n')
    else:
        assert result == json.loads(CERTIFICATE.read_text())
    print('PASS all42 symbolic quantum twists,11 centralizer spaces,8 boundary orbit tables and same-Jordan nonisomorphism;',
          round(time.monotonic()-start, 3), 'seconds', flush=True)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    verify(args.write)
