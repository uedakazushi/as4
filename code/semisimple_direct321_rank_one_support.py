"""Cyclic coefficients and exact torus consistency of rank-one Nakayama blocks."""

from itertools import permutations, product
from functools import cache

from flint import fmpz_mat


@cache
def cyclic_orbits(multiplicities, order, eigenvalues):
    """Return each consistent four-letter cyclic orbit with its character phases."""
    letter_classes = [i for i, count in enumerate(multiplicities) for _ in range(count)]
    weights = [eigenvalues[i] for i in letter_classes]
    seen = set()
    orbits = []
    for first in product(range(4), repeat=4):
        if first in seen:
            continue
        word, phase = first, 0
        coefficients = []
        while word not in seen:
            seen.add(word)
            coefficients.append((word, phase))
            phase = (phase + order + 2 * weights[word[-1]]) % (2 * order)
            word = word[-1:] + word[:-1]
        if phase or sum(weights[i] for i in first) % order:
            continue
        degree = tuple(sum(letter_classes[i] == block for i in first) for block in range(len(multiplicities)))
        adjacent = frozenset((weights[first[i]] + weights[first[(i + 1) % 4]]) % order for i in range(4))
        orbits.append((degree, adjacent, tuple(coefficients)))
    return tuple(orbits)


def supported_orbits(multiplicities, order, eigenvalues, relations):
    active = {a for a, n in relations if n}
    return [orbit for orbit in cyclic_orbits(multiplicities, order, eigenvalues) if orbit[1] <= active]


def binomial_consistency(picked, weights, order, relations):
    """Test all rank-one rectangles, their binomial phases and forced monomial cycles."""
    phases = {word: (i, phase) for i, orbit in enumerate(picked) for word, phase in orbit[2]}
    forced = set()
    binomials, constants = [], []
    for character, dimension in relations:
        assert dimension == 1
        entries = {(w[:2], w[2:]): value for w, value in phases.items() if (weights[w[0]] + weights[w[1]]) % order == character}
        left = sorted({i for i, j in entries})
        right = sorted({j for i, j in entries})
        if not entries or len(entries) != len(left) * len(right):
            return False
        if len(left) == 1:
            forced.add(left[0])
        for i in left[1:]:
            for j in right[1:]:
                exponents = [0] * len(picked)
                phase = 0
                signs = [((left[0], right[0]), 1), ((i, j), 1), ((left[0], j), -1), ((i, right[0]), -1)]
                for position, sign in signs:
                    variable, angle = entries[position]
                    exponents[variable] += sign
                    phase += sign * angle
                if any(exponents):
                    binomials.append(exponents)
                    constants.append([phase])
                elif phase % (2 * order):
                    return False
    for length in range(1, 5):
        for loop in permutations(range(4), length):
            if all(edge in forced for edge in zip(loop, loop[1:] + loop[:1])):
                return False
    if binomials:
        hermite, transform = fmpz_mat(binomials).hnf(transform=True)
        residual = transform * fmpz_mat(constants)
        for i in range(hermite.nrows()):
            if not any(hermite[i, j] for j in range(hermite.ncols())) and int(residual[i, 0]) % (2 * order):
                return False
    return True


def has_full_rank_support(multiplicities, order, eigenvalues, relations):
    assert multiplicities == (1, 1, 1, 1)
    assert order in (24, 32)
    assert all(n == 1 for _, n in relations)
    orbits = supported_orbits(multiplicities, order, eigenvalues, relations)
    for mask in range(1, 1 << len(orbits)):
        if mask.bit_count() < 4:
            continue
        picked = [orbit for i, orbit in enumerate(orbits) if mask & (1 << i)]
        degrees = sorted({orbit[0] for orbit in picked})
        if len(degrees) < 4 or fmpz_mat(degrees).rank() < 4:
            continue
        if binomial_consistency(picked, eigenvalues, order, relations):
            return True
    return False
