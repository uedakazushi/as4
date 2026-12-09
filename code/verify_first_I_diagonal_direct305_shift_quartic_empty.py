"""Exclude the last quartic field on the additive ratio correspondence."""
from collections import Counter
from pathlib import Path
import gzip
import hashlib
import json

from flint import fmpq_poly

from verify_first_I_ex304_shifted_ratio_product import (
    A, B, V, X, k, ZERO, ONE, ENDPOINT, UNITS, embed, sources, univariate,
)

T = fmpq_poly([0, 1])
QUARTIC = (T*T - 2*T)**2 + 1
MODULUS = embed(QUARTIC)
CERT = Path(__file__).resolve().parents[1] / "certificates/first_I_diagonal_direct305_shift_quartic_empty.json.gz"
EXPECTED_UNITS = {0, 1, 2, 3, 5, 9, 10, 11, 14}


def multiply(left, right):
    return (left*right) % MODULUS


def inverse(value):
    gcd, numerator, _ = value.xgcd(QUARTIC)
    assert gcd == 1
    return embed(numerator)


def monic(value):
    """Normalize the leading coefficient in K[A,B,V,X], K=Q[k]/(quartic)."""
    data = value.to_dict()
    head = max(data)[:4]
    scalar = fmpq_poly([data.get(head+(i,), 0) for i in range(4)])
    return multiply(value, inverse(scalar))


def quotient(value, index):
    unit = UNITS[index]
    if index == 14:
        # The only nonrational divisor used is (k^2-1)X + (k^2-2k-1).
        inv = inverse(T*T-1)
        constant = k*k-2*k-1
        assert unit == (k*k-1)*X + constant
        coefficients = {}
        for (a,b,v,x,e),c in value.to_dict().items():
            coefficients.setdefault(x, {})[a,b,v,0,e] = c
        q = ZERO
        carry = ZERO
        for degree in range(max(coefficients), 0, -1):
            coefficient = ENDPOINT.from_dict(coefficients.get(degree, {}))
            carry = multiply(inv, coefficient - multiply(constant,carry))
            q = q*X + carry
    else:
        assert unit.degrees()[4] == 0
        q, remainder = divmod(value, unit)
        assert not remainder
    assert multiply(q, unit) == value
    return q


def check():
    assert QUARTIC.factor()[1] == [(QUARTIC, 1)]
    data = CERT.read_bytes()
    assert hashlib.sha256(data).hexdigest() == "f44dbdbca8b1f03ac15e47c78fa0f63000c4641a1b8b53b8e8e58400ee5724d7"
    tape = json.loads(gzip.decompress(data))
    original = [monic(f % MODULUS) for f in sources()]
    assert len(original) == 20
    values = []
    used = set()
    for op,parents,index,weights in tape:
        assert all(0 <= j < len(values) for j in parents)
        if op == "input":
            result = original[index]
        elif op == "mul":
            result = values[parents[0]]*(A,B,V,X)[index]
        elif op == "div":
            assert index in EXPECTED_UNITS
            used.add(index)
            result = quotient(values[parents[0]], index)
        else:
            assert op == "lin" and len(weights) == len(parents)
            result = sum((multiply(values[j], embed(univariate(w)))
                          for j,w in zip(parents, weights)), ZERO)
        values.append(monic(result))
    assert values[-1] == ONE and used == EXPECTED_UNITS
    assert Counter(op for op,_,_,_ in tape) == {"input":20,"mul":32,"div":58,"lin":58}
    print("PASS. All four residual additive ratios are excluded by 168 exact operations over the quartic field.")


if __name__ == "__main__":
    check()
