"""One skew direction. Verify the marked quartic table and the excluded tangent graph."""
from itertools import combinations_with_replacement, product

import sympy as sp
from flint import fmpq

from verify_scalar_minus_two_even_secant_twisted_cubic_growth import advance


def marked():
    terms = list(combinations_with_replacement("xzb", 4))
    pure = {tuple(sorted(w)): h for w, h in zip(terms, sp.symbols("f:15"))}
    am = sp.symbols("a0:4")
    theta = sp.Symbol("theta")
    basis = ("aa", "az", "xx", "xz", "xb", "zz", "zb", "bb")
    gram = sp.zeros(8)
    for i, first in enumerate(basis):
        for j, last in enumerate(basis):
            w = first+last
            if "a" not in w:
                gram[i, j] = pure[tuple(sorted(w))]
            elif set(w) <= set("az"):
                gram[i, j] = am[w.count("a")-1]
            elif w.count("a") == w.count("b") == 2:
                gram[i, j] = theta
    inner = sp.diag(gram, -theta)
    eta = {tuple(w): sp.eye(9)[:, i] for i, w in enumerate(basis)}
    eta.update({w[::-1]: v for w, v in eta.items()})
    eta["a", "x"] = eta["x", "a"] = sp.zeros(9, 1)
    eta["a", "b"] = sp.eye(9)[:, 8]
    eta["b", "a"] = -eta["a", "b"]
    words = {w: (eta[w[:2]].T*inner*eta[w[2:]])[0]
             for w in product("xzab", repeat=4)}
    assert all(value == words[w[::-1]] == words[w[1:]+w[:1]]
               for w, value in words.items())

    # a^2=x^2, b^2=z^2, xa=zb=0.
    point = {h: 0 for h in (*am, *pure.values())}
    point.update({theta: 1, am[1]: 1, pure[tuple(sorted("xxzz"))]: 1,
                  pure[tuple(sorted("xxbb"))]: 1})
    m = gram.subs(point)
    assert m.rank() == 5
    assert m[:, [2, 3, 5]].rank() == 3
    assert m[:, [2, 3, 4, 5, 6, 1]].rank() == 5
    assert m[:, 0] == m[:, 2] and m[:, 7] == m[:, 5] and m[:, 6].is_zero_matrix


def tangent():
    rows = [dict() for _ in range(7)]
    for i in range(4):
        for j in range(4):
            rows[i+j][i, j] = 1
    rows.append({(0, 1): 1, (1, 0): -1})
    ds = [1, 4]
    im = [{i: fmpq(1)} for i in range(4)]
    for n in range(2, 10):
        d, im = advance(ds[-1], ds[-2], im, rows)
        ds.append(d)
    assert ds == [1, 4, 8, 13, 21, 34, 55, 89, 144, 233]


if __name__ == "__main__":
    marked()
    tangent()
    print("PASS: symbolic 256 words, marked regular rational point and nine-degree tangent obstruction")
