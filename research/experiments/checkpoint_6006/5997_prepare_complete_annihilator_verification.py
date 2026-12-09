"""Prepare all-source dual identities; point tests do not prove generic membership."""
from pathlib import Path
import struct, json, time, hashlib
from flint import fmpq_mat, fmpq_mpoly_ctx, fmpq_mpoly, nmod_mat

start = time.monotonic()
root = Path('work')
data = (root / '5894_double_surface_conditional_708_plus9.bin').read_bytes()
pos = 0
def read(fmt):
    global pos
    value = struct.unpack_from(fmt, data, pos)[0]
    pos += struct.calcsize(fmt)
    return value
def ui(): return read('<I')
def uq(): return read('<Q')
assert ui() == 0x4153344B
ui()
assert (ui(), ui()) == (708, 9)
cols = []
for j in range(717):
    ui()
    col = {}
    for _ in range(ui()):
        row = uq()
        terms = {}
        for _ in range(ui()):
            e, length = ui(), ui()
            assert e >> 16 == 0
            terms[e] = int(data[pos:pos+length])
            pos += length
        col[row] = terms
    cols.append(col)
assert pos == len(data)
ctx = fmpq_mpoly_ctx.get(('k', 'tau'))
aa = json.loads((root / '5900_conditional_parameter_module.json').read_text())['targets'][0]['linear_coefficients']
target = {}
for j, text in enumerate(aa):
    coefficients = fmpq_mpoly(text, ctx).to_dict()
    for row, entries in cols[708+j].items():
        out = target.setdefault(row, {})
        for (a, b), coefficient in coefficients.items():
            assert coefficient.denominator == 1
            for e, c in entries.items():
                x, y = (e & 255) + a, ((e >> 8) & 255) + b
                assert x < 256 and y < 256
                key = int(x + (y << 8))
                out[key] = out.get(key, 0) + int(coefficient) * c
target = {r: {e: c for e, c in v.items() if c} for r, v in target.items()}
target = {r: v for r, v in target.items() if v}
cols = cols[:708] + [target]
meta = json.loads((root / '5993_canonical_left_kernel466_29_matrix.json').read_text())
piv, free, ids = [meta[k] for k in ('pivot_monomial_keys', 'free_monomial_keys', 'source_basis_indices')]
ev = [{r: sum(c*8**(e&255)*9**((e>>8)&255) for e, c in t.items()) for r, t in col.items()} for col in cols]
A = fmpq_mat([[ev[j].get(r, 0) for r in piv] for j in ids])
B = fmpq_mat([[ev[j].get(r, 0) for r in free] for j in ids])
assert nmod_mat([[int(A[i,j]) % 1009 for j in range(466)] for i in range(466)], 1009).det()
W = A.solve(B)
assert fmpq_mat([[ev[j].get(r, 0) for r in piv] for j in range(709)]) * W == fmpq_mat([[ev[j].get(r, 0) for r in free] for j in range(709)])
proposal = root / '5997_point_W13514.txt'
proposal.write_text('\n'.join(str(W[j,q]) + ';' for q in range(29) for j in range(466))+'\n')
excluded = next(j for j in range(708) if j not in ids)
def write(path, point=False, corrupt=None):
    with path.open('wb') as f:
        f.write(struct.pack('<IIII', 0x41533447, 466, 709, 29))
        f.write(struct.pack('<'+'I'*495, *(list(range(466))+list(range(2000,2029)))))
        f.write(struct.pack('<'+'Q'*466, *ids))
        for row in piv+free:
            entries = {j: ({0: ev[j].get(row,0)} if point else col[row]) for j,col in enumerate(cols) if row in col}
            entries = {j: {e:c for e,c in t.items() if c} for j,t in entries.items()}
            entries = {j:t for j,t in entries.items() if t}
            if row == free[0] and corrupt is not None:
                terms = entries.setdefault(corrupt, {}).copy()
                terms[0] = terms.get(0,0)+1
                if not terms[0]: del terms[0]
                entries[corrupt] = terms
            f.write(struct.pack('<I',len(entries)))
            for j,terms in sorted(entries.items()):
                f.write(struct.pack('<QI',j,len(terms)))
                for e,c in sorted(terms.items()):
                    bs = str(c).encode()
                    f.write(struct.pack('<II',e,len(bs)))
                    f.write(bs)
    return {'path':str(path),'bytes':path.stat().st_size,'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
files = [write(root/'5997_all708_PA0_annihilator.bin')]
files += [write(root/'5997_point_all708_PA0.bin',True)]
files += [write(root/'5997_point_corrupt_unselected_source.bin',True,excluded)]
files += [write(root/'5997_point_corrupt_PA0.bin',True,708)]
report = {'status':'ALL708_AND_PA0_DUAL_VERIFICATION_INPUT_PREPARED_POINT_SNAPSHOT_ONLY',
          'rows_checked_per_annihilator':709,'annihilators':29,'coefficients':13514,
          'point':[8,9],'positive_rank_minor_prime':1009,'rank_lower_bound':466,
          'corrupted_unselected_source':excluded,'source_sha256':hashlib.sha256(data).hexdigest(),
          'files':files,'generic_membership_proved':False,'seconds':time.monotonic()-start}
(root/'5997_prepare_complete_annihilator_verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(report['status'],report['seconds'],flush=True)
