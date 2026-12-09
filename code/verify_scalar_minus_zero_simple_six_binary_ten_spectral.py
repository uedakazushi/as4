"""Construct nonzero spectral resultants for both ten-arrow supports."""
from itertools import combinations_with_replacement

from flint import nmod_mat, nmod_poly
from verify_scalar_minus_zero_simple_one_binary import arrow_supports, spectral_terms, spectrum
from verify_scalar_minus_zero_simple_six_binary_cycle import diagonal_minors


SELECTIONS = {
    61: (
        (
            47, 42, 0, 11, 33, 46, 10, 22, 14, 35, 45, 16, 19, 8,
            40, 50, 52, 36, 17, 21, 29, 12,
        ),
        (
            45, 32, 6, 22, 0, 46, 18, 8, 42, 14, 12, 7, 30, 38,
            26, 41, 17, 47, 1, 25, 48, 53,
        ),
    ),
    62: (
        (
            169, 106, 125, 130, 32, 72, 157, 20, 133, 6, 29, 64, 145, 112,
            86, 1, 113, 50, 66, 103, 84, 42, 75, 4, 128, 175, 97, 70,
            79, 41, 55, 0, 33, 139, 37, 100, 51, 88, 81, 131, 161, 134,
            117, 152, 27, 126, 158, 35, 91, 28, 109, 90, 92, 25, 80, 69,
        ),
        (
            19, 129, 59, 89, 151, 95, 105, 80, 83, 125, 142, 34, 2, 73,
            71, 20, 14, 118, 150, 4, 32, 175, 58, 56, 158, 91, 7, 16,
            114, 134, 147, 48, 82, 12, 27, 40, 133, 131, 75, 54, 173, 165,
            106, 70, 139, 65, 107, 155, 39, 160, 163, 62, 136, 9, 1, 140,
        ),
    ),
}


PRIME = 32003
X = nmod_poly([0, 1], PRIME)


def coefficient_rows(minors, degree, even):
    rows = []
    for h in minors:
        # Keep every generic q,r exponent, even if its coefficient vanishes in the test fibre.
        coeff = {}
        for (a, b, i, j, k, r), value in h.terms():
            c = int(value.numerator)*pow(int(value.denominator), -1, PRIME) % PRIME
            term = (i, j, k, r)
            coeff[term] = (coeff.get(term, 0)+c*pow(3, a, PRIME)*pow(7, b, PRIME)) % PRIME
        top = max(sum(t[:3]) for t in coeff)
        for d in range(degree-top+1):
            if even and any((sum(t[:3])+d) % 2 for t in coeff):
                continue
            for word in combinations_with_replacement(range(3), d):
                counts = tuple(word.count(k) for k in range(3))
                rows.append({(i+counts[0], j+counts[1], k+counts[2], r): v
                             for (i, j, k, r), v in coeff.items()})
    monomials = sorted({t[:3] for row in rows for t in row})
    assert (0, 0, 0) in monomials
    indices = {m: i for i, m in enumerate(monomials)}
    matrix = []
    for row in rows:
        vector = [{} for _ in monomials]
        for t, c in row.items():
            vector[indices[t[:3]]][t[3]] = c
        matrix.append(vector)
    return matrix


def assignment_bound(cost):
    """Hungarian dual potentials give a certified lower bound for every permutation sum."""
    n = len(cost)
    left, right = [0]*(n+1), [0]*(n+1)
    matched, predecessor = [0]*(n+1), [0]*(n+1)
    for row in range(1, n+1):
        matched[0] = row
        j = 0
        slack = [10**9]*(n+1)
        visited = [False]*(n+1)
        while True:
            visited[j] = True
            i = matched[j]
            for k in range(1, n+1):
                if not visited[k]:
                    reduced_cost = cost[i-1][k-1]-left[i]-right[k]
                    if reduced_cost < slack[k]:
                        slack[k] = reduced_cost
                        predecessor[k] = j
            new = min((k for k in range(1, n+1) if not visited[k]), key=slack.__getitem__)
            step = slack[new]
            for k in range(n+1):
                if visited[k]:
                    left[matched[k]] += step
                    right[k] -= step
                else:
                    slack[k] -= step
            j = new
            if not matched[j]:
                break
        while j:
            prev = predecessor[j]
            matched[j] = matched[prev]
            j = prev
    assert all(left[i+1]+right[j+1] <= cost[i][j] for i in range(n) for j in range(n))
    return sum(left[1:])+sum(right[1:])


def reduced_determinant(rows):
    low = assignment_bound([[min(a) if a else 10**6 for a in r] for r in rows])
    high = -assignment_bound([[-max(a) if a else 10**6 for a in r] for r in rows])
    determinant = nmod_poly([], PRIME)
    basis = nmod_poly([1], PRIME)
    for x in range(high+1):
        evaluated = [[sum(c*pow(x, j, PRIME) for j, c in entry.items()) % PRIME
                      for entry in row] for row in rows]
        y = int(nmod_mat(evaluated, PRIME).det())
        factor = (y-int(determinant(x)))*pow(int(basis(x)), -1, PRIME) % PRIME
        determinant += factor*basis
        basis *= X-x
    assert not determinant % (X**low)
    return determinant//(X**low), (low, high)


def check():
    _, units, group, equations = spectrum(False)
    graphs = arrow_supports(63, spectral_terms(equations, units), group)
    cases = (
        (61, {(1, 2), (2, 1), (1, 3)}, 4, True, (54, 22), 70, [(1, 8), (1, 8)]),
        (62, {(1, 3), (3, 2), (2, 1)}, 5, False, (176, 56), 60, [(14, 17), (8, 17)]),
    )
    for index, normalize, degree, even, shape, count, expected in cases:
        minors, _, names = diagonal_minors(graphs[index], normalize)
        assert len(names) == 6 and len(minors) == count
        matrix = coefficient_rows(minors, degree, even)
        assert (len(matrix), len(matrix[0])) == shape
        ds, bounds = zip(*(reduced_determinant([matrix[j] for j in ids])
                           for ids in SELECTIONS[index]))
        assert list(bounds) == expected
        assert ds[0].gcd(ds[1]).degree() == 0
        assert any(d.degree() == hi-lo for d, (lo, hi) in zip(ds, bounds))
    print('PASS: both ten-arrow supports require a proper algebraic condition on the spectrum.')


if __name__ == '__main__':
    check()
