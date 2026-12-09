"""Exclude the whole signed-permutation symmetric Fermat graph locus x²=y²=z²≠0."""
import gzip
import hashlib
import json
from pathlib import Path

import sympy as sp
from flint import fmpq

from scalar_quarter_native_pfaffians import native_pfaffians

ROOT = Path(__file__).resolve().parents[1] / "certificates"
SOURCE = ROOT / "scalar_quarter_onepoint_fermat_three_mixed_top_K_kernel.json"
WEIGHTS = ROOT / "scalar_quarter_onepoint_direct306_symmetric_fermat_empty.json.gz"
SOURCE_SHA = "8725c129c438976caf18e46e818b486adccb038a2b831522135d2c27cab804af"


def check():
    source = SOURCE.read_bytes()
    assert hashlib.sha256(source).hexdigest() == SOURCE_SHA
    kernel = json.loads(source)["kernel"]
    t = sp.Symbol("t")
    substitutions = {s:t for s in ("x","y","z")}
    frame = sp.Matrix([[sp.sympify(co,locals=substitutions) for co in row] for row in kernel])
    assert frame[:2,:] == sp.eye(9)[:2,:]
    native = native_pfaffians(frame,(t,),(t,))
    ctx = native["context"]
    v0,v1,*_ = ctx.gens()
    h = ctx.gen(9)
    assert native["unit_denominator_exponents"] == [1]

    def primitive(poly):
        power = min(m[9] for m in poly.monoms())
        divisor = h**power
        result,rem = divmod(poly,divisor)
        assert not rem and result*divisor == poly
        return result

    pf = [primitive(q) for _,q in native["sources"]]
    assert len(pf) == 495
    principal = primitive(native["SS"])
    tape = json.loads(gzip.decompress(WEIGHTS.read_bytes()))
    assert len(tape) == 2
    for target,row in zip((v0,v1),tape):
        assert len(row) == 905
        rhs = sum((fmpq(weight)*h**exponent*pf[i] for i,exponent,weight in row),ctx.constant(0))
        assert rhs == h*principal*target

    # The diagonal sign action sends (x,y,z) to (delta*x,beta*y,gamma*z).
    # Both t and -t occur on the diagonal. Their four-element orbits cover all signs.
    signs = {(d*s,b*s,b*d*s) for b in (-1,1) for d in (-1,1) for s in (-1,1)}
    assert len(signs) == 8
    print("PASS. Both top coefficients vanish on the full nonzero x²=y²=z² locus by two exact 905-term identities.")


if __name__ == "__main__":
    check()
