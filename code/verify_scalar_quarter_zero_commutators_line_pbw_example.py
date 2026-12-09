"""A full AS4 existence proof in the Q11 positive-dimensional c0 projection."""
import json
from itertools import combinations, product
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y, WORDS, LEFT

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_line_pbw_example'
a, b, c, d = Y
D = reconstruct([a*b, b*b, a*c, a*d, b*d, b*c-a*a])
values = {0: 1, 9: 1, 13: -2, 15: 2}
co = D['kernel'] * s.Matrix([values.get(j, 0) for j in range(17)])
C = s.zeros(12)
for z, (j, k) in zip(co, combinations(range(12), 2)):
    C[j, k], C[k, j] = z, -z
assert C.rank() == 6 and C[:6, :6].det() == 16
R = (D['frame'] * C[:, :6]).applyfunc(s.expand)
rules = {(1, 0): {(0, 1): -s.I}, (2, 0): {(0, 2): s.I},
         (3, 0): {(0, 3): s.I}, (2, 1): {(1, 2): -1, (0, 0): 2},
         (3, 1): {(1, 3): -1}, (3, 2): {(2, 3): 1, (1, 1): -s.I}}
explicit = s.zeros(16, 6)
for j, (lead, rhs) in enumerate(rules.items()):
    explicit[4*lead[0]+lead[1], j] = 1
    assert all(word < lead for word in rhs)
    for word, value in rhs.items():
        explicit[4*word[0]+word[1], j] = -value
assert explicit.rank() == R.rank() == s.Matrix.hstack(explicit, R).rank() == 6
def nf(poly):
    pending = {word: s.sympify(co) for word, co in poly.items() if co}
    out = {}
    while pending:
        word = max(pending)
        value = pending.pop(word)
        hit = next((j for j in range(len(word)-1) if word[j:j+2] in rules), None)
        if hit is None:
            out[word] = s.expand(out.get(word, 0) + value)
        else:
            for replacement, factor in rules[word[hit:hit+2]].items():
                target = word[:hit] + replacement + word[hit+2:]
                coefficient = s.expand(pending.get(target, 0) + value*factor)
                if coefficient:
                    pending[target] = coefficient
                else:
                    pending.pop(target, None)
    return {word: value for word, value in out.items() if value}
critical = []
for x, y, z in product(range(4), repeat=3):
    if (x, y) not in rules or (y, z) not in rules:
        continue
    overlap = {}
    for word, value in rules[x, y].items():
        overlap[word+(z,)] = overlap.get(word+(z,), 0) + value
    for word, value in rules[y, z].items():
        overlap[(x,)+word] = overlap.get((x,)+word, 0) - value
    assert not nf(overlap)
    critical.append((x, y, z))
assert len(critical) == 4
W = (D['frame'] * C * D['frame'].T).applyfunc(s.expand)
w = s.Matrix(list(W))
assert (w + s.I*w[LEFT, :]).applyfunc(s.expand) == s.zeros(256, 1)
left = s.Matrix([[w[64*j+16*x+4*y+z] for x, y, z in product(range(4), repeat=3)]
                 for j in range(4)])
assert left.rank() == 4 and W.rank() == 6
report = {'status': 'PASS', 'scope': 'One c0 scalar+i AS4 algebra in Q11 with '
          'positive-dimensional projective commutative base (the reduced line a=b=0).',
          'coordinates': values, 'PBW_order': 'a<b<c<d, degree-lexicographic',
          'critical_words': critical, 'SS_determinant': 16,
          'top_pairing_ranks': [1, 4, 6, 4, 1],
          'rules': [{'lead': lead, 'rhs': [(word, str(co)) for word, co in rhs.items()]}
                    for lead, rhs in rules.items()],
          'regularity': 'Four diamonds imply quadratic PBW and Koszul; Hilbert '
          'series (1-t)^-4 gives finite dual (1+t)^4. The cyclic top descends '
          'and its flattenings prove all Frobenius pairings nondegenerate.',
          'proof_status': 'proof_written', 'audit_status': 'pending',
          'novelty_status': 'unsearched',
          'limitations': ['Existence only; no whole-projection classification or full Aut.']}
(ROOT / 'certificates' / (SLUG + '_certificate.json')).write_text(
    json.dumps(report, indent=2) + '\n')
print('PASS positive-dimensional c0 AS4 PBW example, four diamonds and Frobenius top', flush=True)
