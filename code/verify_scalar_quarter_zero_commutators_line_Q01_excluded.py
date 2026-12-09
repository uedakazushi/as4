"""Entire last positive-dimensional Q01 projection excluded in every fiber.

Two quadratic-field models and one genuine quartic-field model have generic
cubic dimension22. Fresh QQ necessities cover all three models and all roots.
"""
import json
from itertools import combinations, product
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_gaussian_multivariate_function import (
    GaussianMultivariateFunctionField, NativeQuadraticFunctionField,
    NativeQuadraticFraction)
from exact_multivariate_hilbert import hilbert

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_line_Q01_excluded'
a, b, c, d = Y
D = reconstruct([a*a, a*b, b*b, a*c, a*d, b*c]); v = D['symbols']; h = s.Symbol('h')
records = []
def chart(name, substitutions, targets=(), unit=False, extra=()):
    records.append(necessary_chart(D, substitutions, targets, name, SLUG,
        'Q01_ENTIRE_PROJECTION_EXCLUSION_PASS', unit=unit, extra_equations=extra))
chart('abfront', {14: 1, 7: 0}, unit=True)
chart('aafront', {14: 0, 7: 1}, [v[13], v[19], v[18]**2,
    v[17]**2+4*v[17]+2, v[10]-v[17]*v[6],
    v[16]*(v[12]+v[15]), v[16]*(v[11]+2*v[12]),
    v[16]*(v[15]**2-v[4]*v[16])])
common = {7: 1, 14: 0, 18: 0, 6: 0}
chart('v16one_v15zero', {**common, 16: 1, 15: 0},
      [v[13], v[19], v[12], v[11], v[10], v[4], v[1],
       v[17]**2+4*v[17]+2, v[9]-v[17]*v[5],
       h*v[17]*(v[0]+v[3]*v[5])-1])
chart('v16zero_v15zero', {**common, 16: 0, 15: 0},
      [v[13], v[19], v[12], v[11], v[10], v[17]**2+4*v[17]+2,
       v[4]-2*v[5]-(v[17]+4)*v[9]])
chart('v16zero_v15one_PfSSone', {**common, 16: 0, 15: 1},
      [v[13], v[19], v[10], v[8], v[17]**2+4*v[17]+2,
       v[11]+2*v[12]+v[17]+4, 4*v[12]**2+4*v[12]-v[17]-3,
       2*v[1]-(v[17]+4)*v[3]-2*v[12]*(v[17]+2)+2,
       (4*v[12]-v[17])*v[4]-2*(v[17]+2)*v[5]-2*(v[17]+3)*v[9]], extra=[h-1])
# Exact additive actions needed for the complete three-chart normalization.
pairs = list(combinations(range(12), 2)); root, tt = s.symbols('root tt')
values = {j: var for j, var in enumerate(v)}
values.update({7: 1, 14: 0, 13: 0, 19: 0, 18: 0, 17: root, 10: root*v[6]})
C = s.zeros(12)
for co, (j, k) in zip(D['kernel']*s.Matrix([values[j] for j in range(20)]), pairs):
    C[j, k], C[k, j] = co, -co
Z = D['frame']; rows = Z.T.rref()[1]; zi = Z[list(rows), :].inv()
L = s.Matrix(12, 16, lambda j, k: zi[j, rows.index(k)] if k in rows else 0)
actions = {}
for name, entry in [('beta', (0, 1)), ('cb', (1, 2))]:
    P = s.eye(4); P[entry] = tt
    T = (L*s.kronecker_product(P, P)*Z).applyfunc(s.expand)
    assert (s.kronecker_product(P, P)*Z-Z*T).applyfunc(s.expand) == s.zeros(16, 12)
    CN = (T*C*T.T).applyfunc(s.expand)
    full = s.Matrix([CN[j, k] for j, k in pairs]); new = full[D['free_rows'], :]
    assert (D['kernel']*new-full).applyfunc(s.expand) == s.zeros(66, 1)
    assert new[7] == 1 and new[14] == 0
    if name == 'beta':
        assert s.expand(new[15]-v[15]-tt*v[16]) == 0
        assert s.expand(new[4]-v[4]-tt*v[11]-tt*tt*v[16]) == 0
        assert new[16] == v[16]
    else:
        assert s.expand(new[6]-v[6]-tt) == 0 and new[15] == v[15] and new[16] == v[16]
    actions[name] = {str(j): str(new[j]) for j in (4, 6, 11, 12, 15, 16)}
# All four independent diagonal generator scalings preserve this monomial U.
# After the aa front is normalized, v15 and PfSS have independent characters.
assert s.Matrix([[-1, 2, 0, -1], [-1, 4, -1, -2]]).rank() == 2
growth = []
def verify_model(name, indices, quartic=False):
    parameters = s.symbols(' '.join('q'+str(j) for j in indices))
    K0 = GaussianMultivariateFunctionField(*parameters)
    K1 = NativeQuadraticFunctionField(K0, 2)
    if quartic:
        K = NativeQuadraticFunctionField(K1, 2+K1.generator)
        U = NativeQuadraticFraction(K, K1.generator, K1.zero); V = K.generator
        t = -2+U; x = (-1+V)/2
        assert 4*x*x+4*x-t-3 == 0
        z = s.Symbol('z'); modulus = s.Poly(z**4-4*z*z+2, z, domain=s.QQ_I)
        assert modulus.is_irreducible
        def polynomial(element):
            uexpr = z*z-2
            expr = (K0.to_sympy(element.a.a)+uexpr*K0.to_sympy(element.a.b)
                    +z*K0.to_sympy(element.b.a)+z*uexpr*K0.to_sympy(element.b.b))
            return s.Poly(expr, z, domain=s.QQ_I).rem(modulus)
        elements = [K.one, U, V, U*V, t, x, 1+U+V, 2+U*V+s.I*V]
        for left, right in zip(elements, reversed(elements)):
            pp, qq = polynomial(left), polynomial(right)
            assert polynomial(left*right) == (pp*qq).rem(modulus)
            assert polynomial(left/right) == (pp*s.invert(qq, modulus)).rem(modulus)
    else:
        K = K1; t = -2+K.generator
    vv = {j: K(p) for j, p in zip(indices, parameters)}
    vv.update({7: K.one, 17: t})
    if name == 'v16one': vv.update({16: K.one, 9: t*vv[5]})
    elif name == 'v16zero_v15zero': vv[4] = 2*vv[5]+(t+4)*vv[9]
    else:
        vv.update({15: K.one, 11: -2*x-t-4, 12: x})
        vv[1] = (t+4)*vv[3]/2+x*(t+2)-1
        vv[4] = 2*((t+2)*vv[5]+(t+3)*vv[9])/(4*x-t)
    coordinates = [vv.get(j, K.zero) for j in range(20)]
    coeff = [[K.zero for _ in range(12)] for _ in range(12)]
    for row, (j, k) in zip(D['kernel'].tolist(), pairs):
        co = sum((K(r)*coordinates[col] for col, r in enumerate(row) if r), K.zero)
        coeff[j][k], coeff[k][j] = co, -co
    augmented = [coeff[j][:6]+[K(int(j == k)) for k in range(6)] for j in range(6)]
    for col in range(6):
        pivotrow = next(j for j in range(col, 6) if augmented[j][col])
        augmented[col], augmented[pivotrow] = augmented[pivotrow], augmented[col]
        pivot = augmented[col][col]; augmented[col] = [a/pivot for a in augmented[col]]
        for j in range(6):
            if j != col and augmented[j][col]:
                co = augmented[j][col]
                augmented[j] = [a-co*b for a, b in zip(augmented[j], augmented[col])]
    inverse = [r[6:] for r in augmented]
    graph = [[sum((coeff[j+6][ell]*inverse[ell][k] for ell in range(6)), K.zero)
              for k in range(6)] for j in range(6)]
    for j, k in product(range(6), repeat=2):
        assert coeff[j+6][k+6] == sum((graph[j][ell]*coeff[ell][k+6] for ell in range(6)), K.zero)
    relation_matrix = [[sum((K(Z[row, j])*coeff[j][col] for j in range(12) if Z[row, j]), K.zero)
                        for col in range(6)] for row in range(16)]
    relations = [[(j, k, relation_matrix[4*j+k][col]) for j, k in product(range(4), repeat=2)
                  if relation_matrix[4*j+k][col]] for col in range(6)]
    dimensions, stages = hilbert(relations, K, 3)
    assert dimensions == [1, 4, 10, 22]
    growth.append({'model': name, 'parameters': list(map(str, parameters)),
                   'field': 'quartic' if quartic else 'quadratic', 'generic_dimensions': dimensions,
                   'stages': stages, 'all_original_Schur_conditions': True})
    print('PASS uniform A3>=22', name, flush=True)
verify_model('v16one', (0, 2, 3, 5, 8))
verify_model('v16zero_v15zero', (0, 1, 2, 3, 5, 8, 9))
verify_model('v16zero_v15one', (0, 2, 3, 5, 9), quartic=True)
report = {'status': 'PASS', 'scope': 'Entire Q01 c0 scalar +/-i line projection excluded.',
          'exact_QQ_replays': records, 'normalizing_additive_actions': actions,
          'uniform_growth': growth, 'quartic_arithmetic_independent_controls': 16,
          'coverage': 'ab front empty; aa front has v18^2=0 and t^2+4t+2=0. '
          'Field-valued points have v18=0. Additive and diagonal normalizations '
          'give the three displayed models, including all two/four field embeddings.',
          'uniformity': 'Generic cubic rank42 of original polynomial relation presentations '
          'bounds every special fiber rank from above, so A3>=22 everywhere.',
          'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['Lowlength/empty base, independent audit and global AS4 goal remain incomplete.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS entire last Q01 projection excluded: all three models, all roots, A3>=22', flush=True)
