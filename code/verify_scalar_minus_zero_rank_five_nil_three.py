"""All five symmetric lifts for zero commutator, nilpotent partition (3,1)."""
from itertools import combinations, combinations_with_replacement, product

import sympy as sp
from sympy import QQ_I
from verify_scalar_minus_one_odd_remaining_rank_five import signs


a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u = values = sp.symbols("a:u")
pairs = list(combinations_with_replacement(range(4), 2))
skew = list(combinations(range(4), 2))
index = {pair: z for z, pair in enumerate(pairs)}


def lifts():
    pp, qq = sp.diag(0, 0, 1, 0), sp.diag(0, 0, 0, 1)
    yp, pq = sp.zeros(4), sp.zeros(4)
    yp[1, 2] = yp[2, 1] = pq[2, 3] = pq[3, 2] = 1
    return [pp, pp+qq, yp, yp+qq, yp+pq]


def native(extra):
    forms = [sp.zeros(4) for _ in range(5)]
    for form, (left, right) in zip(forms, [(0, 0), (0, 1), (0, 2), (0, 3), (1, 3)]):
        form[left, right] = form[right, left] = 1
    forms[2][1, 1] = -2
    forms.append(extra)
    basis = sp.Matrix([[form[left, right] for form in forms] for left, right in pairs])

    def odd(word):
        return sum((-1)**pos * signs.get(word[:pos]+(letter+1,)+word[pos+1:], 0)
                   for pos, letter in enumerate(word) if letter in (0, 1))

    mixed = sp.Matrix([[sp.Rational(odd((z, v, w, y))+odd((v, z, w, y)), 2)
                        for w, y in skew] for z, v in pairs])
    rows = list(basis.T.rref()[1])
    reduced = basis[rows, :].inv()*mixed[rows, :]
    assert basis*reduced == mixed
    expected = sp.zeros(6)
    for row, col, coeff in [(0, 5, -2), (1, 4, 1), (2, 2, 1), (3, 1, -1), (4, 0, 1)]:
        expected[row, col] = coeff
    assert reduced == expected
    gram = sp.zeros(6)
    for coeff, (row, col) in zip(values, combinations_with_replacement(range(6), 2)):
        gram[row, col] = gram[col, row] = coeff
    schouten = basis*gram*basis.T

    def entry(z, v, y, w):
        return schouten[index[tuple(sorted((z, v)))], index[tuple(sorted((y, w)))]]

    curve = sp.Matrix([[entry(z, w, v, y)-entry(z, y, v, w) for y, w in skew]
                       for z, v in skew])
    return gram, reduced, curve


def residual(kind, lift):
    G, O, K = native(lift)
    if kind < 2:
        column = [-2*l, -k, n, 2*o, 0, t]
        zeros = {l: 0, k: 0, n: 0, o: 0, t: 0}
    elif kind < 4:
        column = [-k-2*l, o, n, u, t, 0]
        zeros = {k: -2*l, o: 0, n: 0, u: 0, t: 0}
    else:
        column = [-k-2*l, o, -k+n, u, 2*o+t, -u]
        zeros = {k: -2*l, o: 0, n: -2*l, u: 0, t: 0}
    assert K[:, 3] == sp.Matrix(column)
    G, K = G.subs(zeros), K.subs(zeros)
    active = [0, 1, 2, 4, 5]
    E = O[:5, active]
    K = K[active, active]
    low = (E.T-K*E.inv()*G[:5, :5]).row_join(-K*E.inv()*G[:5, 5])
    return G[5, :].col_join(low).applyfunc(sp.expand)


def check_charts():
    for kind, lift in enumerate(lifts()):
        M = residual(kind, lift)
        if kind >= 2:
            assert list(M[0, :]) == [f, -2*l, 0, r, 0, 0]
            if kind < 4:
                assert M[2, 5] == 3*l*r and M[4, 5] == 2*l*s+r**2
                assert list(M[5, :].subs(r, 0)) == [-2, 0, 0, 0, 0, 0]
            else:
                assert sp.factor(M[2, 5]) == l*(4*l+3*r)
                assert sp.factor(M[5, 2]) == l*(4*l+r)
                assert M[4, 5].subs(l, 0) == r**2
            continue
        assert list(M[0, :]) == [f, 0, 0, r, 0, u]
        last = M[5, :] if kind == 0 else M[5, :].subs(u, 0)
        assert list(last) == [d*r-2, i*r, m*r, p*r, q*r, r**2]
        assert M[3, 2] == -h*q+m**2+1
        if kind == 0:
            continue
        M = M.subs(r, 0)
        assert list(M[5, :]) == [-a*u/2-2, -b*u/2, -c*u/2, -d*u/2, -e*u/2, -f*u/2]
        M = M.subs(dict.fromkeys([b, c, d, e], 0))
        assert sp.expand(M[1, 4]-M[4, 1]) == 2*h*q
        assert [M[1, 1], M[2, 2], M[4, 4]] == [2*g*m, -f*m, 2*m*s]
        assert sp.factor(M[1, 2]) == h*(j+3*m)
        assert M[1, 4] == -g*s+h*q+j**2+2*j*m+1
        M = M.subs(dict.fromkeys([f, g, s, h], 0))
        assert [sp.factor(M[3, 4]), sp.factor(M[4, 3])] == [-q*(j-m), q*(j+m)]
        assert sp.factor(M[1, 3].subs(q, 0)) == i*(j+m)
        M = M.subs({q: 0, i: 0, a: -4/u})
        roots = sp.groebner([j**2+2*j*m+1, m**2+1], j, m)
        assert all(roots.reduce(v)[1] == 0 for v in M[1:, :])
        assert roots.reduce(sp.expand((1+j)**2-m*(1-j)**2))[1] == 0


def check_ternary_dual():
    # Quotient words by all products of the six original dual quadrics.
    # Order of letters: X,Q,P. Work exactly over Q(i), with c=1.
    field = QQ_I
    unit, root = field.one, field.from_sympy(sp.I)
    relations = [
        {"01": unit, "10": root}, {"21": unit, "12": unit},
        {"00": unit, "21": unit}, {"22": unit, "11": -unit},
        {"02": unit}, {"20": unit},
    ]

    def quotient(degree):
        pivots = {}

        def reduce_row(row):
            for lead in sorted(pivots):
                if lead in row:
                    factor = row[lead]
                    for word, coeff in pivots[lead].items():
                        row[word] = row.get(word, field.zero)-factor*coeff
                        if not row[word]:
                            del row[word]
            return row

        for pos in range(degree-1):
            for letters in product("012", repeat=degree-2):
                left, right = "".join(letters[:pos]), "".join(letters[pos:])
                for relation in relations:
                    row = reduce_row({left+word+right: coeff for word, coeff in relation.items()})
                    if row:
                        lead = min(row)
                        pivots[lead] = {word: coeff/row[lead] for word, coeff in row.items()}
        return 3**degree-len(pivots), reduce_row

    dim, reduce_row = quotient(3)
    assert dim == 1 and reduce_row({"001": unit})
    for left in (True, False):
        for a0, letter in enumerate("012"):
            for b0, middle in enumerate(["10", "21", "22"]):
                word = letter+middle if left else middle+letter
                assert bool(reduce_row({word: unit})) == (a0 == b0)
    assert quotient(4)[0] == 0


def check_relations():
    # The symmetric columns of the native matrix are independent everywhere.
    G, O, _ = native(lifts()[1])
    variables = {key: 0 for key in values if key not in (j, m, p, u)}
    variables[a] = -4/u
    G = G.subs(variables)
    assert sp.factor(G.det()) == -4*j**2*m**2
    xx, xy, xp, xq, yq, pp = sp.symbols("xx xy xp xq yq pp")
    brackets = sp.symbols("B:6")
    columns = list(G*sp.Matrix([xx, xy, xp, xq, yq, pp])+O*sp.Matrix(brackets))
    assert columns == [-4*xx/u-2*brackets[5], j*yq+brackets[4],
                       m*xq+brackets[2], m*xp+p*xq-brackets[1],
                       j*xy+brackets[0], u*pp]
    roots = sp.groebner([j**2+2*j*m+1, m**2+1], j, m)
    assert roots.reduce(sp.expand(1-m+m*(1+m)))[1] == 0
    assert roots.reduce(sp.expand(2*m-(1+m)**2))[1] == 0
    # Full rank after the vertical kernel column and five odd pivots.
    assert O.rank() == 5


def check_ore_extension():
    # Normalize the nonzero c0 to one over the algebraic closure.
    root = sp.I
    twist = {"x": -root, "q": 1, "H": root}
    delta = {"x": (1+root, "H"), "q": (1, "xx"), "H": (0, "")}
    letters = "xHq"

    def normal(terms):
        coefficients = {}
        for value, word in terms:
            inversions = sum(letters.index(a) > letters.index(b)
                             for pos, a in enumerate(word) for b in word[pos+1:])
            key = "".join(sorted(word, key=letters.index))
            coefficients[key] = coefficients.get(key, 0) + root**inversions*value
        return {key: sp.expand(value) for key, value in coefficients.items() if sp.expand(value) != 0}

    def derive(terms):
        result = []
        for value, word in terms:
            factor = 1
            for pos, letter in enumerate(word):
                coeff, replacement = delta[letter]
                result.append((value*factor*coeff, word[:pos]+replacement+word[pos+1:]))
                factor *= twist[letter]
        return result

    for left, right in [("qx", "xq"), ("Hx", "xH"), ("qH", "Hq")]:
        assert not normal(derive([(1, left), (-root, right)]))
    assert not normal(derive([(1, "qq")]))
    for letter in letters:
        coeff, word = delta[letter]
        assert sp.expand(coeff*(twist[letter]+sp.prod(twist[ch] for ch in word))) == 0
        assert not normal(derive(derive([(1, letter)])))
        assert not normal([(1, "qq"+letter), (-twist[letter]**2, letter+"qq")])


if __name__ == "__main__":
    check_charts()
    check_ternary_dual()
    check_relations()
    check_ore_extension()
    print("PASS: five native lifts, rank obstructions, full remaining parameter locus, Ore identities and ternary Frobenius pairs")
