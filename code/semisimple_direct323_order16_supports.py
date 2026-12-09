"""Exhaust the binary supports of the sixteen cyclic coefficients at order 16."""

from itertools import combinations, permutations, product

from flint import fmpz_mat

from semisimple_direct321_rank_one_support import supported_orbits


WEIGHTS = (1, 5, 9, 13)
MULTIPLICITIES = (1, 1, 1, 1)


def blocks(relations):
    orbits = supported_orbits(MULTIPLICITIES, 16, WEIGHTS, relations)
    entries = {word: (i, phase // 2) for i, orbit in enumerate(orbits) for word, phase in orbit[2]}
    result = {}
    for c, rank in relations:
        table = {(w[:2], w[2:]): value for w, value in entries.items() if (WEIGHTS[w[0]] + WEIGHTS[w[1]]) % 16 == c}
        rows = sorted({a for a, b in table})
        cols = sorted({b for a, b in table})
        assert len(table) == len(rows) * len(cols) == 16
        result[c] = rows, cols, {(i, j): table[a, b] for (i, a), (j, b) in product(enumerate(rows), enumerate(cols))}
    return orbits, result


def matching(edges):
    neighbors = {}
    for i, j in edges:
        neighbors.setdefault(i, []).append(j)
    occupied = {}

    def augment(i, seen):
        for j in neighbors[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in occupied or augment(occupied[j], seen):
                occupied[j] = i
                return True
        return False

    return sum(augment(i, set()) for i in neighbors)


def rank_one_masks(table):
    masks = set()
    for rows, columns in product(range(1, 16), repeat=2):
        required, absent = set(), set()
        for (i, j), (index, phase) in table.items():
            selected = rows & (1 << i) and columns & (1 << j)
            (required if selected else absent).add(index)
        if required & absent:
            continue
        choices = [sum(1 << i for i in required)]
        for k in set(range(16)) - required - absent:
            choices += [mask | (1 << k) for mask in choices]
        masks.update(choices)
    return masks


def minor_coefficients(entries, rows, cols):
    """Return nonzero monomial coefficients in ZZ[z]/(z^8+1)."""
    terms = {}
    for p in permutations(range(len(rows))):
        cells = [entries.get((i, cols[j])) for i, j in zip(rows, p)]
        if None in cells:
            continue
        word = tuple(sorted(variable for variable, phase in cells))
        parity = sum(p[i] > p[j] for i, j in combinations(range(len(p)), 2))
        power = (sum(phase for variable, phase in cells) + 8*parity) % 16
        vector = terms.setdefault(word, [0]*8)
        vector[power % 8] += 1 if power < 8 else -1
    return [(word, vector) for word, vector in terms.items() if any(vector)]


def same_group_constraints(entries, rank):
    rows, constants = [], []
    for rr, cc in product(combinations(range(4), rank+1), repeat=2):
        terms = minor_coefficients(entries, rr, cc)
        if len(terms) == 1:
            return None
        if len(terms) != 2:
            continue
        (left, a), (right, b) = terms
        nonzero_a = [(i, x) for i, x in enumerate(a) if x]
        nonzero_b = [(i, x) for i, x in enumerate(b) if x]
        if len(nonzero_a) != 1 or len(nonzero_b) != 1:
            continue
        (i, x), (j, y) = nonzero_a[0], nonzero_b[0]
        if abs(x) != abs(y):
            continue
        rows.append([left.count(k)-right.count(k) for k in range(16)])
        constants.append([i-j+(8 if x*y > 0 else 0)])
    return rows, constants


def polynomial_growth(forbidden, forced):
    for n in range(1, 5):
        for loop in permutations(range(4), n):
            if all(edge in forced for edge in zip(loop, loop[1:]+loop[:1])):
                return False
    allowed = set(product(range(4), repeat=2)) - forbidden
    reachable = allowed | {(i, i) for i in range(4)}
    for k in range(4):
        reachable |= {(i, j) for i, j in product(range(4), repeat=2) if (i, k) in reachable and (k, j) in reachable}
    return not any(sum((a, b) in allowed and (b, a) in reachable for b in range(4)) >= 2 for a in range(4))


def allowed_mask(mask, data, orbits, relations):
    degrees = list({o[0] for i, o in enumerate(orbits) if mask & (1 << i)})
    if fmpz_mat(degrees).rank() != fmpz_mat(degrees + [MULTIPLICITIES]).rank():
        return False
    forbidden, forced = set(), set()
    binomials, constants = [], []
    for c, rank in relations:
        rows, cols, table = data[c]
        entries = {position: entry for position, entry in table.items() if mask & (1 << entry[0])}
        if matching(entries) < rank:
            return False
        for i in {i for i, j in entries}:
            forbidden.add(rows[i])
            if matching((u, v) for u, v in entries if u != i) < rank:
                forced.add(rows[i])
        if c <= 8:
            found = same_group_constraints(entries, rank)
            if found is None:
                return False
            binomials.extend(found[0])
            constants.extend(found[1])
    if not polynomial_growth(forbidden, forced):
        return False
    if binomials:
        h, transform = fmpz_mat(binomials).hnf(transform=True)
        c = transform*fmpz_mat(constants)
        if any(not any(h[i, j] for j in range(16)) and int(c[i, 0]) % 16 for i in range(h.nrows())):
            return False
    return True


def residual_masks(relations):
    orbits, data = blocks(relations)
    first = next(c for c, n in relations if n == 1)
    candidates = rank_one_masks(data[first][2])
    assert len(candidates) == 624
    return sorted(m for m in candidates if allowed_mask(m, data, orbits, relations))
