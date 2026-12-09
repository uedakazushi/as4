"""A second rational ideal-membership witness excluding the whole closed H chart."""
import gzip
import hashlib
import json
from pathlib import Path
import resource
import signal

from flint import fmpq_mpoly, fmpq_mpoly_ctx


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "certificates/first_I_qplus_closed_h_three_coordinates.json"
CERT = ROOT / "certificates/first_I_parentgb_closed_h_empty.json.gz"


def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS, (1536*1024**2,1536*1024**2))
    source = json.loads(BASE.read_bytes())
    with gzip.open(CERT, "rt") as input_file:
        proof = json.load(input_file)
    assert hashlib.sha256(BASE.read_bytes()).hexdigest() == proof["source_sha256"]
    ctx = fmpq_mpoly_ctx.get(("x", "y", "z", "k"))
    assert source["variables"] == list(ctx.names())
    x,y,z,k = ctx.gens()
    f = k*k+2*k-1
    gates = {name:fmpq_mpoly(t,ctx) for name,t in source["gates"].items()}
    e = x*y-x-y*z-y-z-1
    phase = 478*x*k-198*x-2209*y*k+915*y-1632*z*k+676*z+1055*k-437
    scale = 29-70*k
    assert divmod(scale*(29-70*(-2-k)),f)[1] == 1
    assert not divmod(phase-scale*gates["p"],f)[1]
    assert -(y-1)*e == gates["u - y^2 + 2*y + w - 1"]
    assert str(y-1) in source["unit_factors"] and str(z) in source["unit_factors"]
    target = (y-1)**2*z**2*e*phase**3
    assert fmpq_mpoly(proof["target"],ctx) == target
    weights = [fmpq_mpoly(expr,ctx) for expr in proof["weights"]]
    equations = [fmpq_mpoly(expr,ctx) for expr in source["necessary_polynomials"]]
    assert len(weights) == len(equations) == 6
    products = [g*h for g,h in zip(weights,equations)]
    total = sum(products)
    error = total-target
    correction,remainder = divmod(error,f)
    assert not remainder and correction*f == error
    checks = weights+equations+products+[error,total,target,correction,correction*f,phase,scale,e]
    term_count = sum(len(v) for v in checks)
    degree = max(6*i+3*j+6*l for v in checks for i,j,l,h in v.to_dict())
    max_bits = max(max(abs(int(c.p)).bit_length(),int(c.q).bit_length())
                   for v in checks for c in v.coeffs())
    assert term_count <= 100000 and degree <= 100 and max_bits <= 40000
    print(f"PASS closed H empty, exact six-weight identity. {term_count} terms, physical degree {degree}, maximum {max_bits} bits.")


if __name__ == "__main__":
    verify()
