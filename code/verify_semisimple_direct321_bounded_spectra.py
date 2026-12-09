"""Build the finite torsion reference catalogue from quartic weights and Koszul characters."""

import argparse
import json
from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations
from math import gcd, prod
from pathlib import Path

from flint import fmpz_mat

from semisimple_direct321_rank_one_support import has_full_rank_support, supported_orbits


CERTIFICATE = Path(__file__).resolve().parents[1] / 'certificates/semisimple_direct321_bounded_spectra.json'
PARTITIONS = [(4,), (3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)]


@cache
def quartic_rows(size):
    return tuple(tuple(word.count(i) for i in range(size)) for word in combinations_with_replacement(range(size), 4))


def last_smith(matrix, rank):
    return int(matrix.snf()[rank - 1, rank - 1])


def proper_rank_exponents(multiplicities):
    size = len(multiplicities)
    records = []
    for rank in range(1, size):
        allowed = set()
        for rows in combinations(quartic_rows(size), rank):
            matrix = fmpz_mat(rows)
            if matrix.rank() == rank and fmpz_mat(rows + (multiplicities,)).rank() == rank:
                allowed.add(last_smith(matrix, rank))
        records.append(sorted(allowed))
    return records


@cache
def square_lattice_spectra(size):
    """Enumerate all distinct-character solutions to all full-rank independent quartic rows."""
    lattices = {}
    for rows in combinations(quartic_rows(size), size):
        matrix = fmpz_mat(rows)
        if not matrix.det():
            continue
        hermite = matrix.hnf()
        key = tuple(tuple(int(hermite[i, j]) for j in range(size)) for i in range(size))
        if key not in lattices:
            lattices[key] = last_smith(hermite, size)
    solutions = set()
    for hermite, exponent in lattices.items():
        tails = [()]
        for i in reversed(range(size)):
            first_values = {}
            for v in range(exponent):
                first_values.setdefault((-hermite[i][i] * v) % exponent, []).append(v)
            extended = []
            for tail in tails:
                residue = sum(a*b for a, b in zip(hermite[i][i+1:], tail)) % exponent
                extended.extend((v,) + tail for v in first_values.get(residue, []))
            tails = extended
        assert len(tails) == prod(hermite[i][i] for i in range(size))
        for values in tails:
            if len(set(values)) == size:
                div = gcd(exponent, *values)
                solutions.add((exponent // div, tuple(v // div for v in values)))
    return solutions, sorted(set(lattices.values()))


def canonical_order(multiplicities, values):
    return tuple(v for size in sorted(set(multiplicities), reverse=True)
                 for v in sorted(values[i] for i in range(len(values)) if multiplicities[i] == size))


def galois_rep(multiplicities, order, values):
    return min(canonical_order(multiplicities, tuple(k*v % order for v in values))
               for k in range(1, order+1) if gcd(k, order) == 1)


def coarse_spectra(multiplicities):
    size = len(multiplicities)
    candidates = set()
    rank_cache = {}
    for order, values in square_lattice_spectra(size)[0]:
        if canonical_order(multiplicities, values) != values:
            continue
        rows = tuple(d for d in quartic_rows(size) if sum(a*b for a, b in zip(values, d)) % order == 0
                     and all(d[i] != 4 or multiplicities[i] > 1 or 2*values[i] == order for i in range(size)))
        if rows and rows not in rank_cache:
            rank_cache[rows] = fmpz_mat(rows).rank()
        if rank_cache.get(rows) == size:
            candidates.add((order, values))
    return candidates


def small_order_spectra(multiplicities):
    result = set()
    for exponent in (8, 12):
        for values in permutations(range(exponent), len(multiplicities)):
            if values != canonical_order(multiplicities, values):
                continue
            div = gcd(exponent, *values)
            result.add((exponent // div, tuple(v // div for v in values)))
    return result


def quadratic_characters(multiplicities, order, eigenvalues):
    weights = [x for x, n in zip(eigenvalues, multiplicities) for _ in range(n)]
    ambient = Counter((a+b) % order for a in weights for b in weights)
    slots = []
    for i in range(order//2 + 1):
        j = (-i) % order
        cap = min(6, ambient[i], ambient[j])
        if cap:
            step = 2 if i == j and i else 1
            slots.append((i, j, cap, step))

    def selections(index, remaining, entries):
        if index == len(slots):
            if remaining == 0:
                yield tuple(sorted(entries))
            return
        i, j, cap, step = slots[index]
        cost = 1 if i == j else 2
        for count in range(0, min(cap, remaining//cost) + 1, step):
            addition = [(i, count)] if i == j else [(i, count), (j, count)]
            yield from selections(index + 1, remaining - cost*count, entries + addition if count else entries)

    yield from selections(0, 6, [])


def koszul_positive(multiplicities, order, eigenvalues, relations):
    """Euler recurrence in the group ring of the finite cyclic group."""
    hist = [[0]*order for _ in range(3)] + [[1] + [0]*(order-1)]
    linear = list(zip(eigenvalues, multiplicities))
    dual = [((-a) % order, n) for a, n in linear]
    second = [(a, -n) for a, n in relations]
    for degree in range(1, 25):
        current = [-v for v in hist[0]]
        for coeffs, weights in [(hist[3], linear), (hist[2], second), (hist[1], dual)]:
            for shift, coefficient in weights:
                rotated = coeffs[-shift:] + coeffs[:-shift] if shift else coeffs
                current = [x + coefficient*y for x, y in zip(current, rotated)]
        if min(current) < 0:
            return False
        assert sum(current) == (degree+1)*(degree+2)*(degree+3)//6
        hist = hist[1:] + [current]
    return True


def passes(multiplicities, order, eigenvalues, relations):
    rows = tuple(sorted({o[0] for o in supported_orbits(multiplicities, order, eigenvalues, relations)}))
    if not rows or not koszul_positive(multiplicities, order, eigenvalues, relations):
        return False
    rank = fmpz_mat(rows).rank()
    if rank < len(multiplicities):
        return (8 % order == 0 or 12 % order == 0) and fmpz_mat(rows+(multiplicities,)).rank() == rank
    if order in (24, 32):
        return has_full_rank_support(multiplicities, order, eigenvalues, relations)
    return True


def catalogue():
    output = {}
    for mult in PARTITIONS:
        coarse = coarse_spectra(mult)
        candidates = coarse | small_order_spectra(mult)
        conjugates = Counter((q, galois_rep(mult, q, v)) for q, v in candidates)
        accepted = []
        for (q, v), size in sorted(conjugates.items()):
            if any(passes(mult, q, v, rel) for rel in quadratic_characters(mult, q, v)):
                accepted.append([q, list(v), size])
        output[','.join(map(str, mult))] = {
            'proper_rank_smith': proper_rank_exponents(mult),
            'full_rank_independent_smith': square_lattice_spectra(len(mult))[1],
            'coarse_full_rank_spectra': len(coarse),
            'galois_representatives': accepted,
        }
    return output


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate the reference catalogue')
    data = catalogue()
    if parser.parse_args().write:
        CERTIFICATE.write_text(json.dumps(data, indent=2) + '\n')
    assert data == json.loads(CERTIFICATE.read_text())
    counts = [sum(item[2] for item in row['galois_representatives']) for row in data.values()]
    orders = sorted({item[0] for row in data.values() for item in row['galois_representatives']})
    assert counts == [4, 16, 16, 136, 108]
    assert orders == [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 16, 20, 28]
    print(f'PASS bounded semisimple reduction: {sum(counts)} spectra, orders {orders}, multiplicities {counts}')
