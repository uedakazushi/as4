"""Exclude the ENTIRE remaining Q11 boundary by uniform cubic growth.

Fresh primitive QQ eliminations cover two charts. Exact generic quotient maps
give A3>=23 and A3>=22 on every fiber, including all four quartic embeddings.
"""
import json
from itertools import combinations, product
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y
from scalar_quarter_nonreduced_211_cas import replay
from exact_gaussian_multivariate_function import (
    GaussianMultivariateFunctionField, NativeQuadraticFunctionField,
    NativeQuadraticFraction)
from exact_multivariate_hilbert import hilbert

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_line_Q11_boundary_excluded'
a, b, c, d = Y
D = reconstruct([a*b, b*b, a*c, a*d, b*d, b*c-a*a])
v = D['symbols']; base = D['polynomial_ring']; h = s.Symbol('h')
def chart(name, epsilon, targets):
    substitutions = {9: 0, 2: -2-2*v[6], 14: epsilon}
    def sub(pp):
        for j, co in substitutions.items():
            pp = pp.compose(base.gens[j], base.from_expr(s.sympify(co)))
        return pp
    polynomials = {}
    for indices in combinations(range(12), 8):
        pp = sub(D['pfaffian_function'](indices))
        if pp:
            pp = pp.monic(); polynomials[tuple(pp.terms())] = pp
    pf = sub(base.from_expr(D['SS_Pfaffian'])).as_expr()
    variables = [x for j, x in enumerate(v) if j not in substitutions] + [h]
    def fmt(expr):
        return s.sstr(s.Poly(expr, *variables, domain=s.QQ).clear_denoms()[1].as_expr()).replace('**', '^')
    script = 'ring r=0,(' + ','.join(map(str, variables)) + '),dp;\n'
    script += 'ideal I=' + ','.join(fmt(p.as_expr()) for p in polynomials.values()) + ',' + fmt(h*pf-1) + ';\n'
    script += 'ideal G=slimgb(I);if(reduce(poly(1),G)!=1){ERROR("Proper chart");}\n'
    script += 'ideal TARGET=' + ','.join(fmt(t) for t in targets) + ';\n'
    script += '''ideal RT=reduce(TARGET,G);
for(int j=1;j<=ncols(RT);j++){if(RT[j]!=0){ERROR("Necessary target");}}
ideal RI=reduce(I,G);
for(int k=1;k<=ncols(RI);k++){if(RI[k]!=0){ERROR("Original equation");}}
print("Q11_BOUNDARY_EXCLUSION_EXACT_PASS");quit;
'''
    return replay(script, name, SLUG, 'Q11_BOUNDARY_EXCLUSION_EXACT_PASS', timeout=45)

common = [v[1], v[12], v[13], v[15]]
t, k = v[6], v[16]
records = [chart('v14one', 1, common + [t+1, k+1, v[4]-2, v[7]+1,
                                                    4*h-1, v[3]+v[5]+2*v[8]]),
           chart('v14zero', 0, common + [2*t*k+t+k+1, t*t+k*k+3*t+3*k+1,
               8*v[7]*h-34*k*k-13*t-129*k-85,
               17*v[4]*h-22*v[7]*h+6*t+2*k+17,
               v[3]-2*(t+k+1)*v[8]-(t-k)*v[10]])]
# Exact torus characters, including those used to normalize both boundary charts.
generator_weights = [(1, 0, 0), (0, 1, 0), (2, -1, 0), (0, 0, 1)]
frame_weights = []
for q in [a*b, b*b, a*c, a*d, b*d, b*c-a*a]:
    chars = {tuple(sum(mon[j]*generator_weights[j][ell] for j in range(4))
                   for ell in range(3)) for mon in s.Poly(q, *Y).monoms()}
    assert len(chars) == 1; frame_weights.append(next(iter(chars)))
frame_weights += [tuple(generator_weights[j][ell]+generator_weights[k][ell] for ell in range(3))
                  for j, k in combinations(range(4), 2)]
pairs = list(combinations(range(12), 2)); weights = []
for col in range(17):
    chars = {tuple(frame_weights[j][ell]+frame_weights[k][ell] for ell in range(3))
             for row, (j, k) in enumerate(pairs) if D['kernel'][row, col]}
    assert len(chars) == 1; weights.append(next(iter(chars)))
assert weights[2] == weights[6] == weights[16] == (2, 1, 1)
assert weights[14] == (1, 1, 2) and weights[4] == weights[7] == (3, 1, 0)

def verify_model(coordinates, field):
    coeff = [[field.zero for _ in range(12)] for _ in range(12)]
    for row, (j, k) in zip(D['kernel'].tolist(), pairs):
        co = sum((field(r)*coordinates[col] for col, r in enumerate(row) if r), field.zero)
        coeff[j][k], coeff[k][j] = co, -co
    augmented = [coeff[j][:6]+[field(int(j == k)) for k in range(6)] for j in range(6)]
    for col in range(6):
        pivotrow = next(j for j in range(col, 6) if augmented[j][col])
        augmented[col], augmented[pivotrow] = augmented[pivotrow], augmented[col]
        pivot = augmented[col][col]; augmented[col] = [x/pivot for x in augmented[col]]
        for j in range(6):
            if j != col and augmented[j][col]:
                co = augmented[j][col]
                augmented[j] = [x-co*y for x, y in zip(augmented[j], augmented[col])]
    inverse = [row[6:] for row in augmented]
    graph = [[sum((coeff[j+6][ell]*inverse[ell][k] for ell in range(6)), field.zero)
              for k in range(6)] for j in range(6)]
    for j, k in product(range(6), repeat=2):
        assert coeff[j+6][k+6] == sum((graph[j][ell]*coeff[ell][k+6] for ell in range(6)), field.zero)
    frame = D['frame']
    relation_matrix = [[sum((field(frame[row, j])*coeff[j][col]
                            for j in range(12) if frame[row, j]), field.zero)
                        for col in range(6)] for row in range(16)]
    relations = [[(j, k, relation_matrix[4*j+k][col]) for j, k in product(range(4), repeat=2)
                  if relation_matrix[4*j+k][col]] for col in range(6)]
    return hilbert(relations, field, 3)

q0, q5, q8, q10, q11 = s.symbols('q0 q5 q8 q10 q11')
parameters = (q0, q5, q8, q10, q11)
K0 = GaussianMultivariateFunctionField(*parameters)
coords_one = [K0(x) for x in [q0, 0, 0, -q5-2*q8, 2, q5, -1, -1, q8, 0, q10, q11, 0, 0, 1, 0, -1]]
dimensions_one, stages_one = verify_model(coords_one, K0)
assert dimensions_one == [1, 4, 10, 23]
K1 = NativeQuadraticFunctionField(K0, 2)
K = NativeQuadraticFunctionField(K1, 4-2*K1.generator)
u = NativeQuadraticFraction(K, K1.generator, K1.zero); z = K.generator
t = (-2+u+z)/2; k = (-2+u-z)/2
assert 2*t*k+t+k+1 == 0 and t*t+k*k+3*t+3*k+1 == 0
assert 4*t**4+16*t**3+12*t*t-1 == 0
V = s.Symbol('V'); modulus = s.Poly(V**4-8*V**2+8, V, domain=s.QQ_I)
assert modulus.is_irreducible
def polynomial(element):
    # Independent coordinates in QQ(i)[V]/(V^4-8V^2+8).
    U = (4-V*V)/2
    expr = (K0.to_sympy(element.a.a)+U*K0.to_sympy(element.a.b)
            +V*(K0.to_sympy(element.b.a)+U*K0.to_sympy(element.b.b)))
    return s.Poly(expr, V, domain=s.QQ_I).rem(modulus)
controls = 0
elements = [K.one, u, z, u*z, t, k, 1+u+z, 2+u*z+s.I*z]
for left, right in zip(elements, reversed(elements)):
    pp, qq = polynomial(left), polynomial(right)
    assert polynomial(left*right) == (pp*qq).rem(modulus)
    assert polynomial(left/right) == (pp*s.invert(qq, modulus)).rem(modulus)
    controls += 2
y = (34*k*k+13*t+129*k+85)/8
x = (22*y-6*t-2*k-17)/17
assert (1+t)*(x-2*y)*(k+t) == 1
Q0, Q5, Q8, Q10, Q11 = [K(q) for q in parameters]
coords_zero = [Q0, K.zero, -2-2*t, 2*(t+k+1)*Q8+(t-k)*Q10, x, Q5,
               t, y, Q8, K.zero, Q10, Q11, K.zero, K.zero, K.zero, K.zero, k]
dimensions_zero, stages_zero = verify_model(coords_zero, K)
assert dimensions_zero == [1, 4, 10, 22]
report = {'status': 'PASS', 'scope': 'Entire v9=0 Q11 front excluded for c0 scalar +/-i AS4.',
          'exact_necessary_QQ_replays': records, 'v14one_cubic_lower_bound': 23,
          'v14zero_cubic_lower_bound': 22, 'quartic_model': 'u^2=2,z^2=4-2u,t=(-2+u+z)/2,k=(-2+u-z)/2',
          'quartic_polynomial': '4t^4+16t^3+12t^2-1',
          'independent_quartic_arithmetic_controls': controls,
          'v14one_generic_quotient': stages_one, 'v14zero_generic_quotient': stages_zero,
          'uniformity': 'Exact generic ranks of original polynomial cubic presentations bound every fiber rank from above. '
          'The constant quartic field includes all four embeddings; no numerical samples prove exclusion.',
          'front_coverage': 'If v9=f=0, restriction to c,d is free on two generators; otherwise normalize f=1. '
          'After that v14 scales by F/A; if v14=0 the SS Pfaffian scales by A/F, allowing PfSS=1.',
          'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['Other line projections and global AS4 classification remain incomplete.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS entire Q11 boundary excluded: uniform cubic lower bounds 23 and 22', flush=True)
