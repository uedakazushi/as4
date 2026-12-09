"""Check the two-primary intersection by expanding every conjugate and replaying component tests."""

import json
from collections import Counter
from math import gcd

from verify_semisimple_direct321_bounded_spectra import CERTIFICATE
from verify_semisimple_direct326_component_spectra import OUTPUT, smaller_catalogue
from verify_semisimple_two_primary_references import conjugates


def expand(table):
    expanded = set()
    for name, rows in table.items():
        multiplicities = tuple(map(int, name.split(',')))
        for order, values, count in rows:
            weights = [value for value, n in zip(values, multiplicities) for _ in range(n)]
            orbit = conjugates(order, weights)
            assert len(orbit) == count
            assert gcd(order, *values) == 1
            expanded.update((order, w) for w in orbit)
    return expanded


def verify():
    full = json.loads(CERTIFICATE.read_text())
    old = expand({name: data['galois_representatives'] for name, data in full.items()})
    component = smaller_catalogue()
    assert component == json.loads(OUTPUT.read_text())
    components = expand(component)
    primary = set()
    for order, weights in old:
        power_two = order & -order
        odd = order//power_two
        power = 0 if odd == 1 else power_two*pow(4*power_two, -1, odd)
        exponents = tuple((1-4*power)*x % order for x in weights)
        assert power % power_two == 0 and (4*power-1) % odd == 0
        assert all(x % odd == 0 for x in exponents)
        primary.add((power_two, tuple(sorted(x//odd for x in exponents))))
    result = primary & components
    assert (len(old), len(primary), len(components), len(result)) == (280, 104, 102, 74)
    assert result == {(q, e) for q, e in components if q & (q-1) == 0}
    assert Counter(q for q, e in result) == {1: 1, 2: 4, 4: 16, 8: 27, 16: 26}
    orbit_counts = Counter(q for q, e in {(q, min(conjugates(q, e))) for q, e in result})
    assert orbit_counts == {1: 1, 2: 4, 4: 9, 8: 10, 16: 4}
    assert Counter(tuple(sorted(Counter(e).values(), reverse=True)) for q, e in result) == {
        (4,): 4, (3,1): 8, (2,2): 4, (2,1,1): 46, (1,1,1,1): 12}
    assert len([s for s in result if s[0] < 16]) == 48
    print('PASS combined strong descent: 74 two-primary reference spectra, 28 Galois orbits; 26 order-16 entries covered by direct323/325')


if __name__ == '__main__':
    verify()
