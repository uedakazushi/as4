"""Exclude all four branch planes of the Fermat top-edge quadratic."""
import gzip
import hashlib
import json
from pathlib import Path

from flint import fmpq
import sympy as sp

from scalar_quarter_native_pfaffians import native_pfaffians

ROOT = Path(__file__).resolve().parents[1] / "certificates"
FRAME = ROOT / "scalar_quarter_onepoint_fermat_remaining_atlas_certificate.json"
WEIGHTS = ROOT / "scalar_quarter_onepoint_direct309_fermat_ramification_empty.json.gz"


def check():
    data = FRAME.read_bytes()
    assert hashlib.sha256(data).hexdigest() == "16b3eed4ce103058040ee04ac4d362b8c8090a4c598125494dfd0730f263569e"
    row = next(r for r in json.loads(data)["families"] if r["name"] == "three_mixed")
    x,y = sp.symbols("x y")
    names = {"x":x,"y":y,"z":y-x}
    old = sp.Matrix([[sp.sympify(q,locals=names) for q in r] for r in row["kernel"]])
    assert old[:2,:] == -4*sp.eye(9)[3:5,:]
    # The top ratio is 1, hence the coefficients of columns 3 and 4 are equal.
    frame = sp.Matrix.hstack(old[:,3]+old[:,4],*[old[:,i] for i in (0,1,2,5,6,7,8)])
    native = native_pfaffians(frame,(x,y),(y,))
    assert native["unit_denominator_exponents"] == [0,0]
    ctx = native["context"]
    w = ctx.gen(0)
    x,y = ctx.gens()[-2:]
    terms = json.loads(gzip.decompress(WEIGHTS.read_bytes()))
    assert len(terms) == 278 and len(native["sources"]) == 495
    rhs = ctx.constant(0)
    for i,r,s,weight in terms:
        assert r>=0 and s>=0 and r+s<=1
        rhs += fmpq(weight)*x**r*y**s*native["sources"][i][1]
    assert rhs == w*native["SS"]
    signs = {(b,d,b*d) for b in (-1,1) for d in (-1,1)}
    # The coefficient of y is normalized to +1 in y = ±x ±z.
    assert {(a*b,c*b) for a,b,c in signs} == {(i,j) for i in (-1,1) for j in (-1,1)}
    print("PASS. All four parametric ramification planes are excluded by a 278-term rational identity.")


if __name__ == "__main__":
    check()
