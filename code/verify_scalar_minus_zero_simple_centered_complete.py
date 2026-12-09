"""A torus-weight Macaulay calculation excluding twelve nonzero arrows at every centered spectrum."""
from collections import defaultdict
from heapq import heappop, heappush
from itertools import combinations_with_replacement

import sympy as sp
from flint import fmpq, fmpq_poly, fmpz_poly
from verify_scalar_minus_zero_simple_four_binary_supports import slim_check
from verify_scalar_minus_zero_simple_one_binary import (
    ARROWS, EDGES, Q, T, U, Z, arrow, arrow_supports, native_blocks, spectral_terms, spectrum,
)
from verify_scalar_minus_zero_simple_five_six_binary import check_native

VARIABLES = U + T + Q
WEIGHTS = ([tuple(1 if j in e else -1 for j in range(3)) for e in EDGES]
           + [tuple(int(j == a)-int(j == b) for j in range(3)) for a, b in ARROWS]
           + [(0, 0, 0)]*3)
PATH = tuple(sorted(VARIABLES.index(arrow(e)) for e in ((0, 1), (1, 2), (2, 3))))
X = fmpz_poly([0, 1])
DISCRIMINANT = X*(X-1)*(2*X-1)


def weight(monomial):
    return tuple(sum(WEIGHTS[v][j] for v in monomial) for j in range(3))


def core_rows():
    _, gram, mixed, curve = native_blocks((0, 1, Z, 1-Z))
    rows = []
    for equation in gram*mixed.inv().T*curve-mixed:
        num, den = sp.cancel(equation).as_numer_denom()
        assert all(sp.rem(Z*(Z-1)*(2*Z-1), factor, Z) == 0 for factor, _ in sp.factor_list(den)[1])
        terms = {}
        for exponents, coefficient in sp.Poly(num, *VARIABLES).terms():
            if not coefficient:
                continue
            word = tuple(j for j, power in enumerate(exponents) for _ in range(power))
            poly = sp.Poly(coefficient, Z)
            terms[word] = fmpq_poly([fmpq(str(poly.nth(k))) for k in range(poly.degree()+1)])
        weights = {weight(m) for m in terms}
        assert len(weights) == 1
        rows.append((weights.pop(), terms))
    assert len(rows) == 36
    return rows


def macaulay_rows(equations):
    multiples = defaultdict(list)
    for degree in (1, 3):
        for m in combinations_with_replacement(range(len(VARIABLES)), degree):
            multiples[weight(m)].append(m)
    target_weight = weight(PATH)
    columns = {PATH: 0}
    rows = []
    for j, (source_weight, terms) in enumerate(equations):
        needed = tuple(a-b for a, b in zip(target_weight, source_weight))
        for m in multiples[needed]:
            row = {}
            for word, coeff in terms.items():
                col = columns.setdefault(tuple(sorted(word+m)), len(columns))
                row[col] = coeff
            rows.append((row, j, m))
    assert (len(rows), len(columns)) == (1034, 596)
    return rows, len(columns)


def squarefree_integer(poly):
    value = poly // poly.gcd(poly.derivative())
    integral = value.numer()
    return integral // integral.content()


def certificate(raws, ncols, shift):
    # Keep column zero (the path). Eliminate the other columns without inverting
    # a polynomial pivot. Record contents only when making an equation primitive.
    ordered = sorted(raws, key=lambda t: (len(t[0]), len(t[2]), (t[1]+shift) % 36, t[2]))
    rows = [dict(row) for row, _, _ in ordered]
    dependencies = [set() for _ in rows]
    contents = {}
    incident = [set() for _ in range(ncols)]
    priorities, heap = {}, []
    zero = fmpq_poly([])
    for i, row in enumerate(rows):
        for col in row:
            incident[col].add(i)

    def register(poly, used):
        if poly.degree() > 0:
            primitive = squarefree_integer(poly)
            key = tuple(primitive.coeffs())
            used.add(key)
            contents[key] = primitive

    def update(col):
        if col == 0 or not incident[col]:
            return
        n = len(incident[col])
        pivot = min(incident[col], key=lambda i: (len(rows[i]), i))
        width = len(rows[pivot])
        item = ((n-1)*(width-1), width, n, pivot, col)
        if priorities.get(col) != item:
            priorities[col] = item
            heappush(heap, item)

    for col in range(ncols):
        update(col)
    while heap:
        choice = heappop(heap)
        _, _, _, i, col = choice
        if priorities.get(col) != choice or i not in incident[col]:
            continue
        update(col)
        if priorities[col] != choice:
            continue
        pivot = rows[i]
        changed = set(pivot)
        for j in tuple(incident[col]):
            if i == j:
                continue
            row = rows[j]
            changed.update(row)
            a, b = row[col], pivot[col]
            common = a.gcd(b)
            a, b = a//common, b//common
            result = {k: b*f for k, f in row.items()}
            for k, f in pivot.items():
                value = result.get(k, zero)-a*f
                if value:
                    result[k] = value
                    if k not in row:
                        incident[k].add(j)
                elif k in result:
                    del result[k]
                    incident[k].discard(j)
            if result:
                content = next(iter(result.values()))
                for f in result.values():
                    content = content.gcd(f)
                    if content.degree() == 0:
                        break
                used = dependencies[j]
                used.update(dependencies[i])
                register(content, used)
                lead = next(iter(result.values())).leading_coefficient()
                result = {k: (f//content)*(content.leading_coefficient()/lead) for k, f in result.items()}
                if len(result) == 1 and 0 in result:
                    register(result[0], used)
                    product = fmpz_poly([1])
                    for key in sorted(used):
                        f = contents[key]
                        product *= f//product.gcd(f)
                    return product//product.gcd(DISCRIMINANT)
            rows[j] = result
        for k in pivot:
            incident[k].discard(i)
        rows[i] = {}
        for k in changed:
            update(k)
    raise AssertionError('the path column was not isolated')


def swap_pairs(poly):
    # (2z-1)^degree * poly(z/(2z-1)).
    out = fmpz_poly([])
    denominator = fmpz_poly([1])
    for coefficient in reversed(poly.coeffs()):
        out = out*X + coefficient*denominator
        denominator *= 2*X-1
    return out


def square_fiber():
    _, gram, mixed, curve = native_blocks((0, 1, Z, 1-Z))
    fixed = {arrow((0, i)): 1 for i in (1, 2, 3)}
    minimal = Z**2-Z+sp.Rational(1, 2)

    def reduce_entry(f):
        num, den = sp.cancel(f).as_numer_denom()
        return sp.rem(num*sp.invert(den, minimal, Z), minimal, Z)

    inverse = mixed.inv().T.applyfunc(reduce_entry)
    equations = [sp.rem(f.expand(), minimal, Z) for f in gram.xreplace(fixed)*inverse*curve.xreplace(fixed)-mixed]
    variables = list(U)+[arrow(e) for e in ARROWS if arrow(e) not in fixed]+list(Q)+[Z]
    extra = [arrow(e) for e in ((1, 2), (2, 3), (1, 0), (3, 2))]
    inverses = list(sp.symbols('a0:4'))
    slim_check(variables+inverses, equations+[minimal]+[a*b-1 for a, b in zip(inverses, extra)])


def noncentral_four_edge_chart():
    roots, units, group, equations = spectrum(False)
    graph = arrow_supports(15, spectral_terms(equations, units), group)[76]
    permutation = (2, 3, 1, 0)
    changed = tuple(sorted((permutation[i], permutation[j]) for i, j in graph))
    mask = sum(1 << EDGES.index(tuple(sorted((permutation[a], permutation[b]))))
               for k, (a, b) in enumerate(EDGES) if 15 >> k & 1)
    check_native(roots, mask, changed, binary_first=False)


if __name__ == '__main__':
    rows, ncols = macaulay_rows(core_rows())
    first = certificate(rows, ncols, 0)
    second = certificate(rows, ncols, 13)
    assert (first.degree(), second.degree()) == (375, 225)
    common = first.gcd(second)
    assert common.degree() == 10
    common = common.gcd(common(1-X))
    assert common.degree() == 4
    remaining = common.gcd(swap_pairs(common))
    assert remaining == 2*X**2-2*X+1
    square_fiber()
    noncentral_four_edge_chart()
    print('PASS: centered twelve-arrow locus empty, centered classification complete, and noncentral four-edge chart 76 excluded')
