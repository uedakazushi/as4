"""All Q11 rank-six candidates with nonzero ab coefficient in the cd front.

This invariant open part has precisely two graded isomorphism classes.
The other (b^2) front remains a separate classification problem.
"""
import json
from itertools import combinations, product
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y, LEFT
from scalar_quarter_nonreduced_211_cas import replay

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_line_Q11_open_complete'
a, b, c, d = Y
D = reconstruct([a*b, b*b, a*c, a*d, b*d, b*c-a*a])
v = D['symbols']; N = D['kernel']; Z = D['frame']; base = D['polynomial_ring']
h = s.Symbol('h'); variables = [x for j, x in enumerate(v) if j != 9] + [h]
polys = {}
for indices in combinations(range(12), 8):
    pp = D['pfaffian_function'](indices).compose(base.gens[9], base.one)
    if pp:
        pp = pp.monic(); polys[tuple(pp.terms())] = pp
targets = [v[1], v[12], v[13]+2, v[15]-2, v[16], v[4]+2*v[7],
           2*v[2]+3*v[6], v[5]+v[6]*v[7], v[6]**2+8*v[8]+4*v[10],
           2*v[3]+4*v[7]*v[14]+6*v[8]+v[10],
           32*v[11]-16*v[14]*v[6]*v[7]-5*v[6]**3-32*v[6]*v[8]]
def fmt(expr):
    return s.sstr(s.Poly(expr, *variables, domain=s.QQ).clear_denoms()[1].as_expr()).replace('**', '^')
pf = D['SS_Pfaffian'].subs(v[9], 1)
script = 'ring r=0,(' + ','.join(map(str, variables)) + '),dp;\n'
script += 'ideal I=' + ','.join(fmt(p.as_expr()) for p in polys.values()) + ',' + fmt(h*pf-1) + ';\n'
script += 'ideal G=slimgb(I);if(reduce(poly(1),G)!=1){ERROR("Proper chart");}\n'
script += 'ideal TARGET=' + ','.join(fmt(t) for t in targets) + ';\n'
script += '''ideal RT=reduce(TARGET,G);
for(int j=1;j<=ncols(RT);j++){if(RT[j]!=0){ERROR("Necessary target");}}
ideal RI=reduce(I,G);
for(int k=1;k<=ncols(RI);k++){if(RI[k]!=0){ERROR("Original equation");}}
print("Q11_OPEN_COMPLETE_EXACT_PASS");quit;
'''
record = replay(script, 'v9one_all_primitive', SLUG, 'Q11_OPEN_COMPLETE_EXACT_PASS', timeout=60)
q0, q6, q7, q8, q14 = s.symbols('q0 q6 q7 q8 q14')
values = [q0, 0, -3*q6/2, -2*q7*q14-2*q8+q6*q6/8, -2*q7,
          -q6*q7, q6, q7, q8, 1, -q6*q6/4-2*q8,
          q14*q6*q7/2+5*q6**3/32+q6*q8, 0, -2, q14, 2, 0]
subs = dict(zip(v, values))
assert all(s.expand(p.subs(subs, simultaneous=True)) == 0 for p in D['bordered_constraints'])
P = s.factor(D['SS_Pfaffian'].subs(subs, simultaneous=True))
Q = q0-q14*q7*q7+s.Rational(3, 8)*q6*q6*q7
assert s.expand(P-4*Q) == 0
pairs = list(combinations(range(12), 2))
def matrix(coordinates):
    answer = s.zeros(12)
    for co, (j, k) in zip(N*s.Matrix(coordinates), pairs):
        answer[j, k], answer[k, j] = co, -co
    return answer
C = matrix(values)
rows = Z.T.rref()[1]; inverse = Z[list(rows), :].inv()
L = s.Matrix(12, 16, lambda j, k: inverse[j, rows.index(k)] if k in rows else 0)
def frame_action(p):
    t = (L*s.kronecker_product(p, p)*Z).applyfunc(s.cancel)
    assert (s.kronecker_product(p, p)*Z-Z*t).applyfunc(s.cancel) == s.zeros(16, 12)
    return t
def transform(cmat, p):
    t = frame_action(p)
    return (t*cmat*t.T).applyfunc(s.expand)
p_beta = s.eye(4); p_beta[1, 0] = q6/4; p_beta[0, 2] = -q6/4
C1 = transform(C, p_beta)
p_db = s.eye(4); p_db[1, 3] = q7
C2 = transform(C1, p_db)
coordinates2 = s.Matrix([C2[j, k] for j, k in pairs])[D['free_rows'], :]
p_cb = s.eye(4); p_cb[1, 2] = -coordinates2[8]
C3 = transform(C2, p_cb)
canonical = matrix([{0: Q, 9: 1, 13: -2, 14: q14, 15: 2}.get(j, 0) for j in range(17)])
assert (C3-canonical).applyfunc(s.expand) == s.zeros(12)
assert all(p.det() == 1 for p in (p_beta, p_db, p_cb))
# Two independent diagonal characters normalize Q!=0 and q14 to 0 or 1.
characters = s.Matrix([[-2, 3, -1], [-2, 1, 1]])
assert characters.rank() == 2
A, B, F = s.symbols('A B F', nonzero=True)
beta, vv, ww, E, lam = s.symbols('beta vv ww E lam')
general = s.Matrix([[A, 0, -beta*A/B, 0], [beta, B, vv, ww],
                    [0, 0, A*A/B, 0], [0, 0, E, F]])
canon = matrix([{0: 1, 9: 1, 13: -2, 14: lam, 15: 2}.get(j, 0) for j in range(17)])
t = frame_action(general); transformed = (t*canon*t.T).applyfunc(s.cancel)
new = s.Matrix([transformed[j, k] for j, k in pairs])[D['free_rows'], :]
assert s.cancel(new[9]-A**3*F) == 0
assert s.cancel(new[6]+4*A*A*F*beta) == 0
assert s.cancel(new[7].subs(beta, 0)+A**3*ww) == 0
assert s.cancel(new[8].subs({beta: 0, ww: 0})-A*B*F*vv) == 0
reduced = new.subs({beta: 0, ww: 0, vv: 0, F: B**3/A**2})/(A*B**3)
target = s.Matrix([{0: 1, 9: 1, 13: -2, 14: lam*B**4/A**4, 15: 2}.get(j, 0) for j in range(17)])
assert (reduced-target).applyfunc(s.cancel) == s.zeros(17, 1)
# Uniform PBW proof; leading coefficient determinant is independent of lam.
R = (Z*canon[:, :6]).applyfunc(s.expand)
rules = {(1, 0): {(0, 1): -s.I}, (2, 0): {(0, 2): s.I, (0, 3): lam},
         (3, 0): {(0, 3): s.I}, (2, 1): {(0, 0): 2, (1, 2): -1, (1, 3): -s.I*lam},
         (3, 1): {(1, 3): -1}, (3, 2): {(1, 1): -s.I, (2, 3): 1}}
explicit = s.zeros(16, 6)
for j, (lead, rhs) in enumerate(rules.items()):
    explicit[4*lead[0]+lead[1], j] = 1
    assert all(word < lead for word in rhs)
    for word, co in rhs.items(): explicit[4*word[0]+word[1], j] = -co
leadrows = [4*x+y for x, y in rules]
leading_determinant = s.simplify(R[leadrows, :].det())
assert leading_determinant != 0 and not leading_determinant.free_symbols
assert (R*R[leadrows, :].inv()-explicit).applyfunc(s.cancel) == s.zeros(16, 6)
def nf(poly):
    pending = {word: s.expand(co) for word, co in poly.items() if co}; out = {}
    while pending:
        word = max(pending); co = pending.pop(word)
        hit = next((j for j in range(len(word)-1) if word[j:j+2] in rules), None)
        if hit is None: out[word] = s.expand(out.get(word, 0)+co)
        else:
            for replacement, value in rules[word[hit:hit+2]].items():
                targetword = word[:hit]+replacement+word[hit+2:]
                value = s.expand(pending.get(targetword, 0)+co*value)
                if value: pending[targetword] = value
                else: pending.pop(targetword, None)
    return {word: co for word, co in out.items() if co}
critical = []
for x, y, z in product(range(4), repeat=3):
    if (x, y) not in rules or (y, z) not in rules: continue
    overlap = {}
    for word, co in rules[x, y].items(): overlap[word+(z,)] = overlap.get(word+(z,), 0)+co
    for word, co in rules[y, z].items(): overlap[(x,)+word] = overlap.get((x,)+word, 0)-co
    assert not nf(overlap); critical.append((x, y, z))
assert len(critical) == 4 and canon[:6, :6].det() == 16
W = (Z*canon*Z.T).applyfunc(s.expand); w = s.Matrix(list(W))
assert (w+s.I*w[LEFT, :]).applyfunc(s.expand) == s.zeros(256, 1)
flat = s.Matrix([[w[64*j+16*x+4*y+z] for x, y, z in product(range(4), repeat=3)] for j in range(4)])
columns = flat.subs(lam, 0).rref()[1]
minor = s.factor(flat[:, list(columns)].det())
assert minor != 0 and not minor.free_symbols
report = {'status': 'PASS', 'scope': 'Entire invariant Q11 open front v9!=0: '
          'two graded isomorphism classes B0,B1, all candidates regular.',
          'exact_necessary_QQ_replay': record, 'candidate_parameters': list(map(str, values)),
          'SS_Pfaffian': str(P), 'canonical_Q': str(Q),
          'diagonal_characters': characters.tolist(), 'PBW_critical_words': critical,
          'uniform_top_first_flattening_minor': str(minor),
          'full_projection_stabilizer': str(general),
          'full_isomorphism_condition': 'beta=vv=ww=0,F=B^3/A^2,E arbitrary; lamprime=lam*(B/A)^4',
          'Aut_B0': 'Gm^2 semidirect Ga; torus acts on normalized shear with weight (B/A)^4',
          'Aut_B1': 'Gm x mu4 x Ga',
          'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['The v9=0 front of Q11 is not classified by this theorem.',
                         'Other projections and global AS4 goal remain incomplete.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2, default=str)+'\n')
print('PASS Q11 open front completely classified: two PBW classes, full iso/Aut', flush=True)
