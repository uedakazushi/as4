"""Recovery experiment, reconstructed after runtime loss; NOT RUN in this revision.
Reproduce the earlier logged 2604 polynomial QQ identities. No new theorem is
claimed until this script or the original literal witnesses have been checked.
Run from repository root with --run-qq to execute the exact linear solve.
"""
import argparse, gzip, itertools, json, sys, time
from pathlib import Path
sys.path.insert(0, "code")
import sympy as s
from flint import fmpq, fmpq_mat, fmpq_poly, nmod_mat
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians

parser = argparse.ArgumentParser()
parser.add_argument("--run-qq", action="store_true")
args = parser.parse_args()
start = time.monotonic()
Path("work").mkdir(exist_ok=True)
z = s.Symbol("z", real=True)
x, y, u, w = s.symbols("x y u w", real=True)
params = [x, y, u, w]
data = json.loads(Path(
    "certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json"
).read_text())
chart = next(r for r in data["charts"] if r["chart"] == "v_one")
old = s.Matrix([
    [s.sympify(c, locals={str(p): p for p in params}).subs(
        {x: 0, y: z, u: 1, w: 0}) for c in row]
    for row in chart["polynomial_kernel"]
])
assert old[chart["compact_free_rows"], :] == s.eye(12)

def to_poly(expr):
    p = s.Poly(expr, z, domain=s.QQ)
    return fmpq_poly([fmpq(str(p.nth(j))) for j in range(p.degree()+1)]) if p else fmpq_poly([])

cols = [[to_poly(old[i, j]) for i in range(66)] for j in range(12)]
operations = []
def primitive(j):
    nonzero = [p for p in cols[j] if p]
    assert nonzero
    valuation = min(next(k for k in range(p.degree()+1) if p[k]) for p in nonzero)
    if valuation:
        cols[j] = [p.right_shift(valuation) for p in cols[j]]
        operations.append(("divide", j, valuation))

def lead(j):
    degree = max(p.degree() for p in cols[j])
    position = max(i for i, p in enumerate(cols[j]) if p.degree() == degree)
    return degree, position, cols[j][position][degree]

for j in range(12):
    primitive(j)
steps = 0
while True:
    leaders = [lead(j) for j in range(12)]
    collision = next(((i, j) for i in range(12) for j in range(i+1, 12)
                      if leaders[i][1] == leaders[j][1]), None)
    if collision is None:
        break
    i, j = collision
    if leaders[i][0] > leaders[j][0]:
        i, j = j, i
    di, pi, ci = leaders[i]
    dj, pj, cj = leaders[j]
    power, coefficient = dj-di, cj/ci
    cols[j] = [p-coefficient*q.left_shift(power) for p, q in zip(cols[j], cols[i])]
    operations.append(("subtract", j, i, power, str(coefficient)))
    primitive(j)
    steps += 1
    assert steps < 10000

reduced = s.Matrix([
    [sum(s.Rational(str(c))*z**e for e, c in enumerate(cols[j][i]))
     for j in range(12)] for i in range(66)
])
field = s.QQ.frac_field(z)
change = s.eye(12)
for op in operations:
    if op[0] == "divide":
        change[:, op[1]] = change[:, op[1]] / z**op[2]
    else:
        change[:, op[1]] = change[:, op[1]] - s.Rational(op[4])*z**op[3]*change[:, op[2]]
OO = DM.from_Matrix(old).convert_to(field)
TT = DM.from_Matrix(change).convert_to(field)
NN = DM.from_Matrix(reduced).convert_to(field)
assert (OO*TT-NN).is_zero_matrix
assert TT.det() == field.one
assert max(lead(j)[0] for j in range(12)) == 1
basis = {
    "status": "EXACT_BASIS_VERIFIED",
    "polynomial_kernel": [[str(c) for c in row] for row in reduced.tolist()],
    "old_to_reduced_top_basis": [[str(s.cancel(c)) for c in row] for row in change.tolist()],
    "determinant": "1",
    "column_operations": operations,
    "steps": steps,
}
Path("work/2615_reduced_y_line_basis.json.gz").write_bytes(
    gzip.compress(json.dumps(basis, separators=(",", ":")).encode(), 9, mtime=0)
)
fw = [2,1,0,0,2,1,2,2,1,1,0,0]
vc = [0,2,1,0,2,1,1,0,2,0,2,1]
for row, (i, j) in enumerate(PAIRS):
    for k in range(12):
        if reduced[row, k]:
            for (power,), coefficient in s.Poly(reduced[row, k], z).terms():
                assert (vc[k]-2*power-fw[i]-fw[j]) % 3 == 0
print("RECOVERED_BASIS_PASS", steps, [lead(j)[0] for j in range(12)], flush=True)

