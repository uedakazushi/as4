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
        {x: z, y: 0, u: 1, w: 0}) for c in row]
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
Path("work/2607_recovered_x_line_basis.json.gz").write_bytes(
    gzip.compress(json.dumps(basis, separators=(",", ":")).encode(), 9, mtime=0)
)
fw = [2,1,0,0,2,1,2,2,1,1,0,0]
vc = [0,2,1,0,2,1,1,0,2,0,2,1]
for row, (i, j) in enumerate(PAIRS):
    for k in range(12):
        if reduced[row, k]:
            for (power,), coefficient in s.Poly(reduced[row, k], z).terms():
                assert (vc[k]-power-fw[i]-fw[j]) % 3 == 0
print("RECOVERED_BASIS_PASS", steps, [lead(j)[0] for j in range(12)], flush=True)
if not args.run_qq:
    raise SystemExit(0)

native = native_pfaffians(reduced, (z,), ())
ctx = native["context"]
g = ctx.gens()
P = native["SS"]
sources, descriptors = [], []
for ix, p in native["sources"]:
    if not p:
        continue
    for j in range(12):
        for k in range(3):
            if (sum(fw[i] for i in ix)+vc[j]-k) % 3 == 2:
                sources.append(p*g[j]*g[-1]**k)
                descriptors.append([list(ix), j, k])
targets = [P*g[6]**2, P*g[11]**2]
mons = sorted({tuple(map(int, m)) for p in sources+targets for m in p.to_dict()})
lookup = {m: j for j, m in enumerate(mons)}
prime = 1009
def rows(polynomials, columns=None, modular=False):
    indices = lookup if columns is None else {mons[j]: k for k, j in enumerate(columns)}
    output = []
    for p in polynomials:
        rr = [0]*len(indices)
        for mon, coefficient in p.to_dict().items():
            m = tuple(map(int, mon))
            if m in indices:
                rr[indices[m]] = (
                    int(coefficient.numerator)*pow(int(coefficient.denominator), -1, prime) % prime
                    if modular else coefficient
                )
        output.append(rr)
    return output

E, rank = nmod_mat(rows(sources, modular=True), prime).rref()
cc = [next(j for j in range(E.ncols()) if E[k,j]) for k in range(rank)]
del E
order = sorted(range(len(sources)), key=lambda j: len(sources[j].to_dict()))
ET, rank2 = nmod_mat(rows([sources[j] for j in order], cc, True), prime).transpose().rref()
assert rank2 == rank
rr = [order[next(j for j in range(ET.ncols()) if ET[k,j])] for k in range(rank)]
del ET
print("RECOVERED_QQ_MINOR_SELECTED", rank, time.monotonic()-start, flush=True)
A = fmpq_mat(rows([sources[j] for j in rr], cc)).transpose()
B = fmpq_mat(rows(targets, cc)).transpose()
X = A.solve(B, algorithm="dixon")
assert A*X == B
identities = []
for j, target in enumerate(targets):
    answer = ctx.constant(0)
    terms = []
    for k, index in enumerate(rr):
        coefficient = X[k,j]
        if coefficient:
            answer += coefficient*sources[index]
            terms.append({"source": index, "coefficient": str(coefficient)})
    assert answer == target
    identities.append(terms)
    print("RECOVERED_FULL_ORIGINAL_QQ_IDENTITY_PASS", j, flush=True)
report = {
    "status": "PASS_ACTUAL_ALL_PARAMETER_POLYNOMIAL_QQ_IDENTITIES",
    "scope": "Only two necessities on Q=b²+bc+za²: P*v6² and P*v11² in the exact reduced basis. No complete x-line classification.",
    "basis": basis,
    "source_descriptors": descriptors,
    "targets": ["P*v6²", "P*v11²"],
    "identities": identities,
    "seconds": time.monotonic()-start,
}
Path("work/2607_recovered_x_line_square_witnesses.json.gz").write_bytes(
    gzip.compress(json.dumps(report, separators=(",", ":")).encode(), 9, mtime=0)
)
print("RECOVERED_ALL_CLOSED_X_LINE_SQUARE_NECESSITIES_PASS", flush=True)
