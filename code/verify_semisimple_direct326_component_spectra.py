"""Drop torsion references whose component element has smaller order in every admissible quadratic character."""

import argparse
import json
from collections import Counter
from functools import cache
from math import gcd
from pathlib import Path

from flint import fmpz_mat

from verify_semisimple_direct321_bounded_spectra import CERTIFICATE, PARTITIONS, quadratic_characters, koszul_positive, supported_orbits


OUTPUT = Path(__file__).resolve().parents[1] / 'certificates/semisimple_direct326_component_spectra.json'


@cache
def component_order(rows, values, order):
    matrix = fmpz_mat(rows)
    hermite, transform = matrix.transpose().hnf(transform=True)
    rank = hermite.rank()
    inverse = transform.inv()
    assert abs(transform.det()) == 1
    # The columns of the inverse above its cut at rank form a Z basis of sat(rows).
    powers = [int(sum(inverse[i, j]*values[i] for i in range(len(values)))) for j in range(rank)]
    return order // gcd(order, *powers)


def smaller_catalogue():
    previous = json.loads(CERTIFICATE.read_text())
    answer = {}
    for multiplicities in PARTITIONS:
        name = ','.join(map(str, multiplicities))
        kept = []
        for q, exponents, count in previous[name]['galois_representatives']:
            values = tuple(exponents)
            for rel in quadratic_characters(multiplicities, q, values):
                if not koszul_positive(multiplicities, q, values, rel):
                    continue
                rows = tuple(sorted({o[0] for o in supported_orbits(multiplicities, q, values, rel)}))
                if not rows or fmpz_mat(rows).rank() != fmpz_mat(rows + (multiplicities,)).rank():
                    continue
                if component_order(rows, values, q) == q:
                    kept.append([q, exponents, count])
                    break
        answer[name] = kept
    return answer


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    result = smaller_catalogue()
    if parser.parse_args().write:
        OUTPUT.write_text(json.dumps(result, indent=2) + '\n')
    assert result == json.loads(OUTPUT.read_text())
    totals = [sum(row[2] for row in group) for group in result.values()]
    assert totals == [4, 8, 4, 58, 28]
    assert sum(len(group) for group in result.values()) == 43
    orders = Counter()
    for group in result.values():
        for q, _, count in group:
            orders[q] += count
    assert dict(orders) == {1: 1, 2: 4, 3: 3, 4: 16, 5: 1, 6: 5, 7: 2, 8: 27, 10: 1, 12: 8, 14: 2, 16: 26, 20: 2, 28: 4}
    print(f'PASS component descent: 102 spectra in 43 Galois orbits, multiplicity counts {totals}')
