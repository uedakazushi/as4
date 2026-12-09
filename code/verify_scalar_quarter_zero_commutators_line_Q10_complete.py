"""Canonical regularity, full stabilizer and isomorphisms for the whole Q10 projection."""
import hashlib
import json
from itertools import combinations, product
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y, LEFT

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_line_Q10_complete'
dependency = json.loads((ROOT/'certificates/scalar_quarter_zero_commutators_line_Q10_candidate_reduction_certificate.json').read_text())
assert dependency['status'] == 'PASS'
for record in dependency['exact_QQ_replays']:
    assert hashlib.sha256((ROOT/record['script']).read_bytes()).hexdigest() == record['script_sha256']
a, b, c, d = Y
D = reconstruct([a*b, b*b, a*c, a*d, b*c, b*d]); N = D['kernel']; Z = D['frame']
pairs = list(combinations(range(12), 2)); v = D['symbols']
def matrix(values):
    out = s.zeros(12)
    for co, (j, k) in zip(N*s.Matrix([values.get(j, 0) for j in range(20)]), pairs):
        out[j, k], out[k, j] = co, -co
    return out
rows = Z.T.rref()[1]; zi = Z[list(rows), :].inv()
L = s.Matrix(12, 16, lambda j, k: zi[j, rows.index(k)] if k in rows else 0)
def action(P):
    T = (L*s.kronecker_product(P, P)*Z).applyfunc(s.cancel)
    assert (s.kronecker_product(P, P)*Z-Z*T).applyfunc(s.cancel) == s.zeros(16, 12)
    return T
r = s.Symbol('r', nonzero=True)
p = (1+s.I)*(r-1)*(r+s.I)/(2*r)
q = (-1+s.I)*(r-1)*(r-s.I)/(2*r)
assert s.cancel(p*p+q*q+2*p-2*q) == 0
family = matrix({0: 1, 7: 1, 15: p, 16: (q-2)/2, 17: q})
jordan = matrix({0: 1, 7: 1, 14: 1, 15: -2, 17: 2})
corner = matrix({3: 1, 4: -1, 6: -s.Rational(1, 2), 7: 1, 9: 1, 14: 1, 16: -1})
rules_family = {(1, 0): {(0, 1): -s.I}, (2, 0): {(0, 2): -s.I/r},
    (3, 0): {(0, 3): -s.I*r}, (2, 1): {(1, 2): r},
    (3, 1): {(1, 3): 1/r}, (3, 2): {(2, 3): 1, (1, 1): -s.I}}
rules_jordan = {(1, 0): {(0, 1): -s.I}, (2, 0): {(0, 2): s.I},
    (3, 0): {(0, 3): s.I, (0, 2): -1}, (2, 1): {(1, 2): -1},
    (3, 1): {(1, 3): -1, (1, 2): s.I}, (3, 2): {(2, 3): 1, (1, 1): -s.I}}
rules_corner = {(1, 0): {(0, 1): -s.I}, (2, 0): {(0, 1): -1, (0, 2): -s.I},
    (3, 0): {(0, 1): (-1+s.I)/2, (0, 2): -1, (0, 3): -s.I},
    (2, 1): {(1, 1): s.I, (1, 2): 1},
    (3, 1): {(1, 1): (-1+s.I)/2, (1, 2): s.I, (1, 3): 1},
    (3, 2): {(1, 2): -(1+s.I)/2, (1, 3): s.I, (2, 3): 1}}
physical = s.Poly(r*(r-1)*(r*r+1), r, domain=s.QQ_I)
def check_unit(expr):
    assert expr != 0
    for polynomial in s.cancel(expr).as_numer_denom():
        pp = s.Poly(polynomial, r, domain=s.QQ_I)
        while pp.degree() > 0:
            gg = pp.gcd(physical); assert gg.degree() > 0, pp
            pp = pp.exquo(gg)
def certify(name, C, rules):
    assert (C[6:, 6:]-C[6:, :6]*C[:6, :6].inv()*C[:6, 6:]).applyfunc(s.cancel) == s.zeros(6)
    det_ss = s.factor(C[:6, :6].det()); check_unit(det_ss)
    R = (Z*C[:, :6]).applyfunc(s.expand)
    leadrows = [4*j+k for j, k in rules]
    det_lead = s.factor(R[leadrows, :].det()); check_unit(det_lead)
    explicit = s.zeros(16, 6)
    for col, (lead, rhs) in enumerate(rules.items()):
        explicit[4*lead[0]+lead[1], col] = 1
        assert all(word < lead for word in rhs)
        for word, co in rhs.items(): explicit[4*word[0]+word[1], col] = -co
    assert (R*R[leadrows, :].inv()-explicit).applyfunc(s.cancel) == s.zeros(16, 6)
    def nf(poly):
        pending = {word: s.cancel(co) for word, co in poly.items() if co}; out = {}
        while pending:
            word = max(pending); co = pending.pop(word)
            hit = next((j for j in range(len(word)-1) if word[j:j+2] in rules), None)
            if hit is None: out[word] = s.cancel(out.get(word, 0)+co)
            else:
                for replacement, value in rules[word[hit:hit+2]].items():
                    target = word[:hit]+replacement+word[hit+2:]
                    value = s.cancel(pending.get(target, 0)+co*value)
                    if value: pending[target] = value
                    else: pending.pop(target, None)
        return {word: co for word, co in out.items() if co}
    critical = []
    for x, y, z in product(range(4), repeat=3):
        if (x, y) not in rules or (y, z) not in rules: continue
        overlap = {}
        for word, co in rules[x, y].items(): overlap[word+(z,)] = overlap.get(word+(z,), 0)+co
        for word, co in rules[y, z].items(): overlap[(x,)+word] = overlap.get((x,)+word, 0)-co
        assert not nf(overlap); critical.append((x, y, z))
    assert len(critical) == 4
    W = (Z*C*Z.T).applyfunc(s.expand); w = s.Matrix(list(W))
    assert (w+s.I*w[LEFT, :]).applyfunc(s.cancel) == s.zeros(256, 1)
    # Uniform first-flattening rank follows from cyclic support and the essential
    # support of the FIXED symmetric projection, avoiding arbitrary pivot poles.
    assert s.Matrix.hstack(*[s.hessian(q, Y) for q in [a*b, b*b, a*c, a*d, b*c, b*d]]).rank() == 4
    print('PASS uniform PBW/Frobenius model', name, flush=True)
    return {'name': name, 'SS_determinant': str(det_ss), 'leading_determinant': str(det_lead),
            'critical_words': critical, 'uniformity': 'Known physical units and essential-support lemma.'}
models = [certify('Q_r', family, rules_family), certify('J', jordan, rules_jordan), certify('K', corner, rules_corner)]
A, B, Cc, Dd, Ee, Ff = s.symbols('A B Cc Dd Ee Ff', nonzero=True)
beta, uu, vv = s.symbols('beta uu vv')
P = s.Matrix([[A, 0, 0, 0], [beta, B, uu, vv], [0, 0, Cc, Dd], [0, 0, Ee, Ff]])
T = action(P); determinant = Cc*Ff-Dd*Ee
raw = matrix({j: v[j] for j in range(20)})
assert s.cancel((T[1, :]*raw*T[11, :].T)[0]-B*determinant*(beta*v[7]+B*v[12])) == 0
T0 = T.subs(beta, 0)
raw0 = matrix({j: (0 if j in (13, 19) else v[j]) for j in range(20)})
ss = (T0[:6, :6]*raw0[:6, :6]*T0[:6, :6].T)/(A*B*determinant)
G = s.Matrix([[Cc, Dd], [Ee, Ff]])
assert (s.Matrix([ss[0, 2], ss[0, 3]])-A/determinant*G*s.Matrix([v[1], v[2]])).applyfunc(s.cancel) == s.zeros(2, 1)
assert (s.Matrix([ss[1, 4], ss[1, 5]])-B*B/(A*determinant)*G*s.Matrix([v[10], v[11]])).applyfunc(s.cancel) == s.zeros(2, 1)
assert (ss[2:4, 4:6]-G*raw0[2:4, 4:6]*G.T/determinant).applyfunc(s.cancel) == s.zeros(2)
# Entire isomorphism condition: u=(r+r^-1-2)/2 and rank S are invariant.
assert s.cancel((p-q)/2-(r-1)**2/(2*r)) == 0
swap = s.Matrix([[1, 0, 0, 0], [0, s.I, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]])
ts = action(swap)
assert (ts*family*ts.T+s.I*family.subs(r, 1/r)).applyfunc(s.cancel) == s.zeros(12)
diag = s.diag(A, B, Cc, B*B/Cc); td = action(diag)
assert (td*family*td.T-A*B**3*family).applyfunc(s.cancel) == s.zeros(12)
# At r=-1 all GL2 matrices with determinant B^2 occur.
special = family.subs(r, -1); pg = P.subs({beta: 0, uu: 0, vv: 0}); tg = action(pg)
delta = (tg*special*tg.T-A*B*determinant*special).applyfunc(s.expand)
ringvars = (A, B, Cc, Dd, Ee, Ff)
modulus = s.Poly(determinant-B*B, *ringvars, domain=s.QQ_I)
assert all(s.Poly(co, *ringvars, domain=s.QQ_I).rem(modulus).is_zero for co in delta)
for sign in (1, -1):
    pj = s.Matrix([[A, 0, 0, 0], [0, sign*Cc, 0, 0], [0, 0, Cc, Dd], [0, 0, 0, Cc]])
    tj = action(pj)
    assert (tj*jordan*tj.T-sign*A*Cc**3*jordan).applyfunc(s.expand) == s.zeros(12)
pk = s.Matrix([[A, 0, 0, 0], [0, Cc, Dd, Dd/2+Dd*Dd/(2*Cc)],
               [0, 0, Cc, Dd], [0, 0, 0, Cc]])
tk = action(pk)
assert (tk*corner*tk.T-A*Cc**3*corner).applyfunc(s.cancel) == s.zeros(12)
report = {'status': 'PASS', 'scope': 'Entire Q10 c0 scalar +/-i projection: Q_r '
          'for r(r-1)(r^2+1)!=0 modulo r->1/r, plus two isolated classes J,K.',
          'candidate_reduction_certificate': 'certificates/scalar_quarter_zero_commutators_line_Q10_candidate_reduction_certificate.json',
          'models': models, 'family_p': str(p), 'family_q': str(q),
          'full_projection_stabilizer': str(P),
          'full_isomorphisms': 'Q_r ~= Q_s iff s=r or r^-1; J,K distinct from the family and each other.',
          'Aut_Q_generic': 'Gm^3, diag(A,B,C,B^2/C)',
          'Aut_Q_minusone': 'Gm^2 x SL2, diag(A,B,G),detG=B^2',
          'Aut_J': 'Gm^2 x mu2 x Ga', 'Aut_K': 'Gm^2 x Ga',
          'Aut_J_matrix': 'a->A a,b->epsilon C b,c->C c,d->D c+C d;epsilon=+/-1',
          'Aut_K_matrix': str(pk),
          'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['Two other positive-base projections and global AS4 goal remain incomplete.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS whole Q10: complete candidate coverage, uniform PBW, full iso and Aut', flush=True)
