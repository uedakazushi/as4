"""Verify a localized unit certificate for the actual general q-plus phase equations."""
from collections import Counter
import gzip
import hashlib
import resource
import signal
import json
from math import gcd, lcm
from pathlib import Path

from flint import fmpq, fmpq_mpoly_ctx, fmpz

from first_I_qplus_structural_four_invariant_rows import source_rows

CERT = Path(__file__).resolve().parents[1] / "certificates/first_I_qplus_structural_four_invariant_empty.json.gz"
RING = fmpq_mpoly_ctx.get(("y", "z", "T", "v", "g"))
y, z, T, v, g = RING.gens()
UNITS = (T, z - 1, y - 1, T + z, T + 2 * y - z, 2 * T * y + 2 * z * y - z * z,
         z - y, z, y, v - 1, v + 1, v, v - 1 - 2 * z * v, g)


def coefficient_pair(poly):
    coeffs = poly.to_dict()
    assert all(e[-1] < 2 for e in coeffs)
    return tuple(RING.from_dict({e[:-1]: c for e, c in coeffs.items() if e[-1] == i}) for i in (0, 1))


def primitive(pair):
    """Use one positive rational scalar on both K-coordinates of a node."""
    coeffs = pair[0].coeffs() + pair[1].coeffs()
    assert coeffs
    unit = fmpq(lcm(*(int(c.q) for c in coeffs)), gcd(*(int(c.p) for c in coeffs)))
    return tuple(unit * part for part in pair)


def replay(rows, instructions):
    sources = [coefficient_pair(h) for h in rows]
    history = []
    counts = Counter()
    for step in instructions:
        op, *args = step
        if op == "source":
            i, = args
            assert 0 <= i < len(sources)
            result = sources[i]
        elif op in ("multiply", "divide"):
            i, index = args
            assert 0 <= i < len(history)
            if op == "multiply":
                assert 0 <= index < len(RING.gens())
                result = [h * RING.gens()[index] for h in history[i]]
            else:
                assert 0 <= index < len(UNITS)
                quotients = [divmod(h, UNITS[index]) for h in history[i]]
                assert all(not rem for _, rem in quotients)
                result = [a for a, _ in quotients]
        else:
            assert op == "combine" and args
            result = [RING.constant(0), RING.constant(0)]
            for i, first, second in args:
                assert 0 <= i < len(history)
                a, b = fmpz(first), fmpz(second)
                h, j = history[i]
                result[0] += a * h + b * j
                result[1] += b * h + (a - 2 * b) * j
        history.append(primitive(result))
        counts[op] += 1
    left, right = history[-1]
    assert left.is_constant() and right.is_constant() and (left or right)
    return counts


def main():
    resource.setrlimit(resource.RLIMIT_AS, (2 * 1024**3, 2 * 1024**3))
    signal.alarm(120)
    assert hashlib.sha256(CERT.read_bytes()).hexdigest() == "ea8668bc687225984c5130a6d951573b8ad2e8f66c429a3195c44360fba4f6d8"
    with gzip.open(CERT, "rt") as stream:
        packet = json.load(stream)
    assert packet["field"] == "k^2+2k-1"
    assert packet["variables"] == ["y", "z", "T", "v", "g"]
    assert packet["units"] == list(map(str, UNITS))
    counts = replay(source_rows(), packet["instructions"])
    assert counts == {"source": 18, "combine": 535, "divide": 447, "multiply": 278}
    print("PASS exact original general q-plus unit certificate", dict(counts))


if __name__ == "__main__":
    main()
