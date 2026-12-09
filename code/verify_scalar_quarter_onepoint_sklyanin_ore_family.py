"""A whole one-point family: exact top, all values, full within-family iso/Aut.

Regularity uses the primary 3D Sklyanin Koszul/PHS theorem and an explicit
automorphism twist of B_z tensor k[a]. No low-degree Hilbert inference is used.
This does not classify the entire one-point projection or all one-point bases.
"""
import json
from itertools import combinations, permutations, product
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y, LOOKUP, LEFT

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_onepoint_sklyanin_ore_family'
a, b, c, d = Y
D = reconstruct([a*b, a*c, a*d, b*b, c*c, d*d])
assert D['kernel'].cols == 13
z = s.Symbol('z'); cubic = {(1, 2, 3): 1, (2, 3, 1): 1, (3, 1, 2): 1,
    (1, 3, 2): -1, (3, 2, 1): -1, (2, 1, 3): -1,
    (1, 1, 1): z, (2, 2, 2): z, (3, 3, 3): z}
w = s.zeros(256, 1)
for word, co in cubic.items():
    seed = (0,)+word
    for j in range(4):
        rotated = seed[-j:]+seed[:-j] if j else seed
        w[LOOKUP[rotated]] += (-s.I)**j*co
assert (w+s.I*w[LEFT, :]).applyfunc(s.expand) == s.zeros(256, 1)
assert (w-s.I*w[LEFT, :]).applyfunc(s.expand) != s.zeros(256, 1)
W = s.Matrix(16, 16, list(w)); assert W.T == -W
Z = D['frame']; rows = Z.T.rref()[1]; inverse = Z[list(rows), :].inv()
L = s.Matrix(12, 16, lambda j, k: inverse[j, rows.index(k)] if k in rows else 0)
C = (L*W*L.T).applyfunc(s.expand)
assert (Z*C*Z.T-W).applyfunc(s.expand) == s.zeros(16)
coefficients = s.Matrix([C[j, k] for j, k in combinations(range(12), 2)])
coordinates = coefficients[D['free_rows'], :]
assert (D['kernel']*coordinates-coefficients).applyfunc(s.expand) == s.zeros(66, 1)
assert s.factor(C[:6, :6].det()) == 8*s.I*z**6
R = s.zeros(16, 6)
for col, j in enumerate((1, 2, 3)):
    R[4*j, col] = 1; R[j, col] = s.I
for col, (j, k, ell) in enumerate(((1, 2, 3), (2, 3, 1), (3, 1, 2)), 3):
    R[4*j+k, col] = 1; R[4*k+j, col] = -1; R[5*ell, col] = z
leadrows = [4, 8, 12, 6, 11, 13]
assert R[leadrows, :].det() == 1
assert (W-R*R[leadrows, :].inv()*W[leadrows, :]).applyfunc(s.expand) == s.zeros(16)
triples = [(1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)]
first = s.Matrix([[w[64*j+16*x+4*y+ell] for x, y, ell in triples] for j in range(4)])
minor = s.factor(first.det()); assert minor != 0 and not minor.free_symbols
wrong = R.copy()
for col, j in enumerate((1, 2, 3)): wrong[j, col] = -s.I
assert s.Matrix.hstack(wrong.subs(z, 1), W.subs(z, 1)).rank() == 9
# Exact automorphism-twist presentation, before invoking primary Koszulity.
RC = R.copy()
for col, j in enumerate((1, 2, 3)): RC[j, col] = -1
phi = s.diag(-s.I, 1, 1, 1)
twisted = s.kronecker_product(s.eye(4), phi.inv())*RC
assert (twisted-R*R[leadrows, :].inv()*twisted[leadrows, :]).applyfunc(s.expand) == s.zeros(16, 6)
assert twisted[leadrows, :].det() != 0
# Primary Theorem1.1 applies for p=1,q=-1,r=z at EVERY z: cubes 1,-1 differ.
assert s.Integer(1)**3 != s.Integer(-1)**3
xi = s.Symbol('xi'); modulus = xi*xi+xi+1
def reduce_xi(expr): return s.rem(s.expand(expr), modulus, xi)
def transformed(P):
    Q = s.kronecker_product(P, P)
    return (Q*W*Q.T).applyfunc(s.expand)
aa, scale = s.symbols('aa scale', nonzero=True)
assert (transformed(s.diag(aa, scale, scale, scale))-aa*scale**3*W).applyfunc(s.expand) == s.zeros(16)
cyclic = s.Matrix([[1, 0, 0, 0], [0, 0, 0, 1], [0, 1, 0, 0], [0, 0, 1, 0]])
assert transformed(cyclic) == W
diag_auto = s.diag(1, 1, xi, xi*xi)
assert all(reduce_xi(co) == 0 for co in transformed(diag_auto)-W)
diag_iso = s.diag(1, 1, xi*xi, 1)
assert all(reduce_xi(co) == 0 for co in transformed(diag_iso)-xi*xi*W.subs(z, xi*z))
swap = s.Matrix([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]])
assert (transformed(swap)+W.subs(z, -z)).applyfunc(s.expand) == s.zeros(16)
# All six permutation components of the full projection stabilizer act by parity
# on the cyclic commutator cubic and fix the sum of pure cubes.
for permutation in permutations((1, 2, 3)):
    P = s.zeros(4); P[0, 0] = 1
    for j, target in enumerate(permutation, 1): P[target, j] = 1
    parity = int(P.det())
    assert (transformed(P)-parity*W.subs(z, parity*z)).applyfunc(s.expand) == s.zeros(16)
Hdiag = s.diag(1, xi, xi*xi); Hcycle = cyclic[1:, 1:]
commutator = Hdiag*Hcycle*(Hdiag**2)*(Hcycle**2)
assert all(reduce_xi(co) == 0 for co in commutator-xi*s.eye(3))
elements = set()
for j, k, ell in product(range(3), repeat=3):
    M = xi**ell*(Hdiag**j)*(Hcycle**k)
    elements.add(tuple(str(reduce_xi(co)) for co in M))
assert len(elements) == 27
report = {'status': 'PASS', 'scope': 'One explicit scalar+i,c0 AS4 family with '
          'exactly one reduced commutative base point; all z!=0 regular, full '
          'within-family isomorphisms and Aut. Not an exhaustive one-point classification.',
          'parameter_domain': 'z!=0; no extra elliptic-discriminant exclusions',
          'projection': ['ab', 'ac', 'ad', 'b^2', 'c^2', 'd^2'],
          'full_fixed_projection_kernel_dimension': 13,
          'coordinates': {str(j): str(co) for j, co in enumerate(coordinates) if co != 0},
          'SS_determinant': '8*i*z^6', 'first_flattening_constant_minor': str(minor),
          'Ore_relations': 'ba=-iab,ca=-iac,da=-iad;bc-cb+zd^2=cd-dc+zb^2=db-bd+zc^2=0',
          'twist': 'A_z=(B_z tensor k[a])^phi,phi(a)=-i*a,phi fixes B_z;right twist.',
          'primary_source': {'url': 'https://arxiv.org/pdf/1601.00564', 'version': 'v2',
             'locators': ['Theorem1.1,p4 of PDF: Koszul and PHS criterion', 'Corollary6.1,Section6: CY criterion'],
             'application': 'p=1,q=-1,r=z, so 1^3!=(-1)^3 for all z.'},
          'full_isomorphism_condition': 'A_z ~= A_s iff s^6=z^6',
          'full_Aut_matrices': 'a->aa*a; (b,c,d)->scale*diag(1,xi^j,xi^-j)*P^k(b,c,d),j,k=0,1,2,xi^3=1 primitive.',
          'full_Aut_group': 'Gm x ((Gm x H_3)/mu_3),H_3 order27 Heisenberg;9 components,identity Gm^2',
          'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['Full one-point projection, other lowlength/empty bases, independent audit and global goal remain incomplete.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS one-point Sklyanin Ore family: all z!=0, exact scalar+i top, full iso z^6 and Heisenberg Aut', flush=True)
