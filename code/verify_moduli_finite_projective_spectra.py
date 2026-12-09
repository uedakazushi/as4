"""Full letter-weight support on the finite-projective-stabilizer locus.

With --list, print each surviving Galois representative, every quadratic
character passing the support test, and its orbit and multidegree counts.
The source catalogue counts unordered spectra before Galois identification.
"""
import argparse
from collections import Counter
import json

from flint import fmpz_mat
from verify_semisimple_direct321_bounded_spectra import (
    CERTIFICATE, koszul_positive, quadratic_characters, supported_orbits,
)


def support_counts(multiplicities, order, exponents):
    for relations in quadratic_characters(multiplicities, order, exponents):
        orbits = supported_orbits(multiplicities, order, exponents, relations)
        rows = {tuple(orbit[2][0][0].count(i) for i in range(4)) for orbit in orbits}
        if len(rows) >= 4 and fmpz_mat(sorted(rows)).rank() == 4:
            if koszul_positive(multiplicities, order, exponents, relations):
                yield relations, len(orbits), len(rows)


def excluded_by_full_group(mult, order, exp):
    if order == 16:
        return "OS1/RO2–4"
    if order == 8 and mult == (2, 1, 1):
        return "eighth-root binary plane A–C"
    if order == 4 and mult == (1,)*4:
        return "fourth-root simple"
    if order == 4 and mult == (2, 1, 1) and exp in ((1, 0, 3), (1, 2, 3)):
        return "FB1 rows 2 and 3"
    return None


def catalogue(show):
    counts, refined, orders, orbits_kept = Counter(), Counter(), Counter(), Counter()
    excluded = Counter()
    for shape, data in json.loads(CERTIFICATE.read_text()).items():
        mult = tuple(map(int, shape.split(",")))
        for order, values, size in data["galois_representatives"]:
            exponent = tuple(values)
            tests = list(support_counts(mult, order, exponent))
            if not tests:
                continue
            counts[mult] += size
            source = excluded_by_full_group(mult, order, exponent)
            if source:
                excluded[source] += size
                continue
            refined[mult] += size
            orders[order] += size
            orbits_kept[mult] += 1
            if show:
                print(f"{mult} order {order}, exponents {values}, conjugates {size}, "
                      f"(relation character, cyclic orbits, distinct multiplicities) {tests}")
    assert list(counts.values()) == [4, 8, 4, 56, 20]
    assert list(refined.values()) == [4, 8, 4, 16, 17]
    assert sorted(excluded.values()) == [1, 4, 12, 26]
    assert sum(refined.values()) == 49
    print("By multiplicity before and after group exclusions:", dict(counts), dict(refined))
    print("Remaining by order:", dict(sorted(orders.items())))
    print("Remaining Galois orbits by multiplicity:", dict(orbits_kept))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="show every surviving support test")
    catalogue(parser.parse_args().list)
