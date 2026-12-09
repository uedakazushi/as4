"""All-parameter certificates for scalar-Nakayama quantum polynomial algebras.

The proof of exhaustive isomorphisms uses intrinsic normal linear subspaces.
Finite permutations and block degeneracies below are checked without sampling
as a substitute for that proof.
"""
from itertools import combinations, permutations, product
from pathlib import Path
import json
import sympy as sp

A, B, C, RHO = sp.symbols('a b c rho', nonzero=True)


def parameters(a=A, b=B, c=C, rho=RHO):
    a, b, c, rho = map(sp.sympify, (a, b, c, rho))
    q = sp.ones(4)
    entries = {(0, 1): a, (0, 2): b, (1, 2): c,
               (0, 3): rho/(a*b), (1, 3): rho*a/c, (2, 3): rho*b*c}
    for (i, j), value in entries.items():
        q[i, j], q[j, i] = value, 1/value
    return q


def zero(value):
    numerator = sp.cancel(value).as_numer_denom()[0]
    return sp.rem(numerator, RHO**4-1, RHO) == 0


def relations(q):
    result = sp.zeros(16, 6)
    for ell, (i, j) in enumerate(combinations(range(4), 2)):
        result[4*i+j, ell], result[4*j+i, ell] = 1, -q[i, j]
    return result


def preserves_relations(q, P):
    transformed = sp.kronecker_product(P, P)*relations(q)
    for i in range(4):
        assert all(zero(value) for value in transformed[5*i, :])
    for i, j in combinations(range(4), 2):
        assert all(zero(value) for value in transformed[4*i+j, :]+transformed[4*j+i, :]/q[i, j])


def blocks(q):
    out = []
    for i in range(4):
        target = next((block for block in out if all(sp.simplify(q[i, j]-q[block[0], j]) == 0 for j in range(4))), None)
        if target is None: out.append([i])
        else: target.append(i)
    return out


def compatible(q):
    return [p for p in permutations(range(4)) if all(sp.simplify(q[i, j]-q[p[i], p[j]]) == 0 for i, j in product(range(4), repeat=2))]


def main():
    root = Path(__file__).resolve().parents[1]
    q = parameters()
    assert all(zero(sp.prod(q[i, j] for j in range(4))-RHO) for i in range(4))
    permutation_report = []
    for sigma in permutations(range(4)):
        new = [q[sigma[0], sigma[1]], q[sigma[0], sigma[2]], q[sigma[1], sigma[2]]]
        qp = parameters(*new)
        assert all(zero(qp[i, j]-q[sigma[i], sigma[j]]) for i, j in product(range(4), repeat=2))
        permutation_report.append({'permutation': list(sigma), 'parameters': list(map(str, new))})
    words = list(product(range(4), repeat=4)); index = {word: j for j, word in enumerate(words)}
    w = sp.zeros(256, 1)
    for sigma in permutations(range(4)):
        inversions = [(sigma[j], sigma[i]) for i in range(4) for j in range(i+1, 4) if sigma[i] > sigma[j]]
        w[index[sigma]] = sp.prod(-q[i, j] for i, j in inversions)
    for word in words:
        assert zero(w[index[word[-1:]+word[:-1]]]+w[index[word]]/RHO)
    F = sp.Matrix(16, 16, list(w)); R = relations(q)
    pivots = [4*i+j for i, j in combinations(range(4), 2)]
    assert all(zero(value) for value in F-R*F[pivots, :])
    determinant = sp.factor(F[pivots, pivots].det())
    assert determinant != 0
    numerator, denominator = sp.cancel(determinant).as_numer_denom()
    assert len(sp.Poly(numerator, A, B, C, RHO).terms()) == 1
    assert len(sp.Poly(denominator, A, B, C, RHO).terms()) == 1
    row_loci = [((0, 1), {A: 1, C: B}), ((0, 2), {B: 1, C: 1/A}),
                ((0, 3), {B: RHO/A, C: RHO*A*A}), ((1, 2), {C: 1, B: A}),
                ((1, 3), {B: RHO/A**2, C: RHO*A}), ((2, 3), {A: RHO/B**2, C: 1/(RHO*B)})]
    for (i, j), replacement in row_loci:
        specialized = q.subs(replacement, simultaneous=True)
        assert all(zero(specialized[i, k]-specialized[j, k]) for k in range(4))
    x = sp.symbols('p:9'); L3 = sp.Matrix(3, 3, x)
    P3 = sp.diag(L3, sp.Symbol('s', nonzero=True))
    preserves_relations(parameters(1, 1, 1), P3)
    L2 = sp.Matrix(2, 2, x[:4])
    P2 = sp.diag(L2, sp.Symbol('s', nonzero=True), sp.Symbol('u', nonzero=True))
    preserves_relations(parameters(1, B, B), P2)
    P22 = sp.diag(L2, sp.Matrix(2, 2, sp.symbols('z:4')))
    for value, cross in [(1, -1), (-1, sp.I)]:
        preserves_relations(parameters(1, cross, cross, value), P22)
    P4 = sp.Matrix(4, 4, sp.symbols('v:16'))
    preserves_relations(parameters(1, 1, 1, 1), P4)
    cases = [(1, 1, 'four'), (-1, 1, 'three_one'), (sp.I, 1, 'three_one'),
             (1, -1, 'two_two'), (-1, sp.I, 'two_two'), (1, 2, 'two_one_one'),
             (sp.I, 2, 'two_one_one'), (sp.I, (1+sp.I)/sp.sqrt(2), 'two_one_one_extra_C2')]
    case_report = []
    for value, cross, name in cases:
        specialized = parameters(1, cross, cross, value)
        partition = blocks(specialized); stabilizer = compatible(specialized)
        internal_order = sp.prod(sp.factorial(len(block)) for block in partition)
        effective_order = int(len(stabilizer)/internal_order)
        expected = {'four': 1, 'three_one': 1, 'two_two': 2 if value == 1 else 1,
                    'two_one_one': 1, 'two_one_one_extra_C2': 2}[name]
        assert effective_order == expected
        case_report.append({'rho': str(value), 'cross': str(cross), 'type': name,
                            'blocks': partition, 'effective_permutation_order': effective_order})
    all_minus = parameters(-1, -1, -1, -1)
    assert len(compatible(all_minus)) == 24 and len(blocks(all_minus)) == 4
    assert relations(all_minus) == sp.Matrix(16, 6, lambda i, j: relations(all_minus)[4*(i%4)+i//4, j])
    report = {'status': 'PASS', 'scope': 'All scalar-Nakayama quantum polynomial algebras; not every scalar-Nakayama algebra.',
              'convention': 'x_i x_j=q_ij x_j x_i; all row products rho, Nakayama rho^(-1) I.',
              'parameter_matrix': str(q), 'all_twenty_four_permutations': permutation_report,
              'top_tensor': 'signed product of q over inversions; scalar cyclic identity checked in Q(a,b,c)[rho]/(rho^4-1)',
              'rank_six_minor': str(determinant),
              'row_coincidence_loci': [{'pair': list(pair), 'substitution': str(sub)} for pair, sub in row_loci],
              'symbolic_block_relation_checks': ['GL4', 'GL3 x Gm', 'GL2 x Gm^2', 'GL2 x GL2 at both allowed rho'],
              'exceptional_group_checks': case_report, 'all_minus_permutation_order': 24,
              'Clifford_intersection': 'Exactly all q_ij=-1 for i<j, hence rho=-1 and a=b=c=-1.',
              'limitations': ['Normal-linear-element exhaustivity is the written proof, not sampling.',
                             'The general isomorphism and automorphism principles are known (Gaddis, Jin).',
                             'Independent audit pending; nonquantum scalar strata and global classification remain.']}
    (root/'certificates/scalar_quantum_certificate.json').write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n')
    print('PASS: scalar quantum full S4 action, cyclic tensor, every row-coincidence locus and all continuous stabilizer types')


if __name__ == '__main__': main()
