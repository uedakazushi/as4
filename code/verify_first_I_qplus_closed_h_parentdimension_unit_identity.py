#!/usr/bin/env python3
"""Replay the characteristic-zero Nullstellensatz certificate for closed H=0."""
import gzip
import hashlib
import json
from pathlib import Path
import resource
import signal

from flint import fmpq_mpoly, fmpq_mpoly_ctx

ROOT = Path(__file__).resolve().parents[1]
CERTS = ROOT / "certificates"
SOURCE = CERTS / "first_I_qplus_closed_h_three_coordinates.json"
WITNESS = CERTS / "first_I_qplus_closed_h_parentdimension_unit_identity.json.gz"
SOURCE_SHA256 = "a62065f9bb3ba35eb1e3efc3a90bbb4c85f762e994a4e7824799e1f3ff5d28d0"
WITNESS_SHA256 = "1756547dbf3a220adaf51fc015802a1cf14e7afe9792f3480ca626e0fe4dfdb3"


def verify():
    signal.alarm(120)
    resource.setrlimit(resource.RLIMIT_AS, (2*1024**3, 2*1024**3))
    source_blob = SOURCE.read_bytes()
    witness_blob = WITNESS.read_bytes()
    assert hashlib.sha256(source_blob).hexdigest() == SOURCE_SHA256
    assert hashlib.sha256(witness_blob).hexdigest() == WITNESS_SHA256
    source = json.loads(source_blob)
    witness = json.loads(gzip.decompress(witness_blob))
    assert witness["three_coordinate_sha256"] == SOURCE_SHA256
    ctx = fmpq_mpoly_ctx.get(("x","y","z","k"))
    x, y, z, k = ctx.gens()
    relation = k*k+2*k-1
    gate = x*y-x-y*z-y-z-1
    assert str(y-1) in source["unit_factors"] and str(z) in source["unit_factors"]
    actual_gate = fmpq_mpoly(source["gates"]["u - y^2 + 2*y + w - 1"], ctx)
    assert actual_gate == (1-y)*gate
    den = int(witness["positive_integer_denominator"])
    assert den > 0 and den.bit_length() == 1937
    equations = [fmpq_mpoly(s,ctx) for s in source["necessary_polynomials"]]
    weights = [fmpq_mpoly(s,ctx) for s in witness["integer_numerators"]]
    assert len(equations) == len(weights) == 6
    assert [len(w) for w in weights] == [344,176,198,0,0,90]
    target = den*(y-1)**5*z**2*gate
    products = [w*f for w,f in zip(weights,equations)]
    residual = sum(products, ctx.constant(0))-target
    correction, remainder = divmod(residual, relation)
    assert not remainder and residual == correction*relation
    observed = [*equations,*weights,*products,target,residual,correction,correction*relation]
    assert sum(len(poly) for poly in observed) < 100000
    terms = [item for poly in observed for item in poly.to_dict().items()]
    degree = max(6*i+3*j+6*l for (i,j,l,h),_ in terms)
    bits = max(abs(int(v.numerator)).bit_length() for _,v in terms)
    assert degree <= 100 and bits < 40000
    assert all(int(v.denominator) == 1 for _,v in terms)
    print(f"PASS closed H=0 AS empty; exact unit identity; "
          f"{sum(len(w) for w in weights)} weight terms; physical degree {degree}; {bits} bits")


if __name__ == "__main__":
    verify()
