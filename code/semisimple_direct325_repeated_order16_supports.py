"""Rank-full binary supports at order 16 with one repeated eigenspace."""

from itertools import combinations, product

from flint import fmpz_mat

from semisimple_direct323_order16_supports import matching, minor_coefficients, polynomial_growth
from verify_semisimple_direct321_bounded_spectra import quadratic_characters, koszul_positive, supported_orbits


M = (2, 1, 1)
A, B, C = (1, 5, 9), (1, 5, 13), (1, 9, 13)


def setup(values):
    permitted = [r for r in quadratic_characters(M, 16, values) if koszul_positive(M, 16, values, r)]
    assert len(permitted) == 1
    relations = permitted[0]
    orbits = supported_orbits(M, 16, values, relations)
    weights = (values[0],) + values
    entries = {word: (i, phase//2) for i, o in enumerate(orbits) for word, phase in o[2]}
    matrices = {}
    for character, rank in relations:
        table = {(w[:2], w[2:]): coef for w, coef in entries.items() if (weights[w[0]]+weights[w[1]]) % 16 == character}
        rows = sorted({a for a, b in table})
        cols = sorted({b for a, b in table})
        matrices[character] = rows, cols, {(rows.index(i), cols.index(j)): val for (i, j), val in table.items()}
    return relations, orbits, matrices


def rectangle_masks(rows, cols, entries, n):
    choices = set()
    for left in range(1, 1 << len(rows)):
        for right in range(1, 1 << len(cols)):
            rectangle = {(i, j) for i, j in product(range(len(rows)), range(len(cols))) if left & (1 << i) and right & (1 << j)}
            if not rectangle <= entries.keys():
                continue
            required = {entries[pos][0] for pos in rectangle}
            absent = {coef[0] for pos, coef in entries.items() if pos not in rectangle}
            if required & absent:
                continue
            masks = [sum(1 << i for i in required)]
            for k in set(range(n))-required-absent:
                masks += [x | (1 << k) for x in masks]
            choices.update(masks)
    return choices


def vector_pairs(orbits):
    """Coefficients of a single repeated-plane letter, anchored at that letter."""
    groups = {}
    for i, orbit in enumerate(orbits):
        if orbit[0][0] != 1:
            continue
        word = orbit[2][0][0]
        index = next(j for j, x in enumerate(word) if x in (0, 1))
        anchor = word[index+1:] + word[:index]
        groups.setdefault(anchor, []).append(i)
    return [groups[key] for key in sorted(groups, key=lambda key: (key != (2, 2, 2), key))]


def viable(mask, relations, matrices, count):
    forced, forbidden = set(), set()
    binomials, phases = [], []
    for character, rank in relations:
        rows, cols, table = matrices[character]
        entries = {pos: coeff for pos, coeff in table.items() if mask & (1 << coeff[0])}
        if matching(entries) < rank:
            return False
        for i in {i for i, j in entries}:
            forbidden.add(rows[i])
            if matching((u, v) for u, v in entries if u != i) < rank:
                forced.add(rows[i])
        if character > 8:
            continue
        for rr, cc in product(combinations(range(len(rows)), rank+1), combinations(range(len(cols)), rank+1)):
            terms = minor_coefficients(entries, rr, cc)
            if len(terms) == 1:
                return False
            if len(terms) != 2:
                continue
            (word, x), (other, y) = terms
            a = [(j, t) for j, t in enumerate(x) if t]
            b = [(j, t) for j, t in enumerate(y) if t]
            if len(a) != 1 or len(b) != 1 or abs(a[0][1]) != abs(b[0][1]):
                continue
            binomials.append([word.count(j)-other.count(j) for j in range(count)])
            phases.append([a[0][0]-b[0][0]+(8 if a[0][1]*b[0][1] > 0 else 0)])
    if not polynomial_growth(forbidden, forced):
        return False
    if binomials:
        h, u = fmpz_mat(binomials).hnf(transform=True)
        angles = u*fmpz_mat(phases)
        if any(not any(h[i, j] for j in range(count)) and int(angles[i, 0]) % 16 for i in range(h.nrows())):
            return False
    return True


def ranked_masks(values):
    relations, orbits, matrices = setup(values)
    fields = vector_pairs(orbits)
    candidates = min((rectangle_masks(*matrices[c], len(orbits)) for c, n in relations if n == 1), key=len)
    result = []
    for mask in sorted(candidates):
        degrees = list({o[0] for i, o in enumerate(orbits) if mask & (1 << i)})
        if fmpz_mat(degrees).rank() != 3:
            continue
        first = next(pair for pair in fields if any(mask & (1 << i) for i in pair))
        assert len(first) == 2
        if mask & (1 << first[1]):
            continue
        if viable(mask, relations, matrices, len(orbits)):
            result.append(mask)
    return result
