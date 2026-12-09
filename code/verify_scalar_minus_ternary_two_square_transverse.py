"""Exact cubic dependencies, skew-dual equations and the transverse resultant."""
from itertools import product

import sympy as sp


def cubic_dependencies():
    x, y, z = range(3)
    words = list(product(range(3), repeat=3))
    classes = {word: word for word in words}

    def representative(word):
        while classes[word] != word:
            word = classes[word]
        return word

    for letter in (x, y, z):
        for left, right in [((x, x, letter), (y, y, letter)),
                            ((letter, x, x), (letter, y, y))]:
            classes[representative(left)] = representative(right)

    def column(terms):
        vector = sp.zeros(len(words), 1)
        for word, coefficient in terms:
            vector[words.index(representative(word))] += coefficient
        return vector

    def double_bracket(i, j, k):
        return column([((i, j, k), 1), ((j, i, k), -1),
                       ((k, i, j), -1), ((k, j, i), 1)])

    def bracket_z(i, j):
        return column([((i, j, z), 1), ((z, i, j), -1)])

    triples = [(y, z, x), (z, x, y), (z, x, x),
               (y, z, y), (x, y, x), (x, y, y)]
    matrix = sp.Matrix.hstack(*(double_bracket(*triple) for triple in triples),
                              bracket_z(x, x), bracket_z(x, y), bracket_z(y, x))
    assert matrix.nullspace() == [sp.Matrix([-1, -1, 0, 0, 0, 0, 0, -1, 1])]


def relations_and_resultant():
    a, b, c, k, u, s = sp.symbols("a b c k u s")
    g = 1 + (a+b)*c + k*a*b
    v, x, y, z = range(4)
    pairs = list(product(range(4), repeat=2))

    def column(terms):
        return sp.Matrix([terms.get(pair, 0) for pair in pairs])

    native = []
    dual = []
    for i, j, ell, coeff in [(x, y, z, a), (y, z, x, b), (z, x, y, c)]:
        native.append(column({(v, i): 1, (i, v): 1, (j, ell): -coeff, (ell, j): coeff}))
        dual.append(column({(v, i): 1, (i, v): -1}))
        dual.append(column({(j, ell): 1, (ell, j): 1}))
    native += [column({(x, x): 1, (y, y): -1}),
               column({(z, z): 1, (x, x): -k, (x, y): -u, (y, x): u}),
               column({(v, v): 1, (x, x): -g, (x, y): -a*b*u, (y, x): a*b*u})]
    dual += [column({(y, z): 1, (v, x): a}),
             column({(z, x): 1, (v, y): b}),
             column({(x, y): 1, (v, z): c, (z, z): u, (v, v): a*b*u}),
             column({(x, x): 1, (y, y): 1, (z, z): k, (v, v): g})]
    assert sp.Matrix.hstack(*native).T * sp.Matrix.hstack(*dual) == sp.zeros(6, 10)
    delta = u**2*(1+(a+b)*c)**2 + k*g*c**2
    resultant = sp.resultant(u*s**2+c*s+a*b*u, k*s**2+g, s)
    assert sp.expand(resultant-delta) == 0
    assert sp.expand(g-b*c-a*c-k*a*b) == 1
    assert sp.expand(delta.subs(k, 0)-u**2*g.subs(k, 0)**2) == 0
    # An excluded locus and a good double root of the first binary quadric.
    assert delta.subs({a: 1, b: -1, c: 1, k: -1, u: sp.sqrt(2)}) == 0
    assert delta.subs({a: 1, b: 1, c: 2, u: 1, k: 0}) == 25
    h = sp.symbols("h")
    bound = 1-3*h+h**2*(1+2/(1+h))
    assert sp.cancel(bound-(1-h)*(1-h-h**2)/(1+h)) == 0


def linear_boundary():
    # Compute the six cubic multiples in the quotient by x² and y².
    x, y, z = range(3)
    words = [w for w in product(range(3), repeat=3)
             if all(pair not in ((x, x), (y, y)) for pair in zip(w, w[1:]))]
    assert len(words) == 17
    cases = [
        ((1, 0), (1, 0), (0, 0), 12),
        ((1, 0), (2, 0), (0, 0), 12),
        ((0, 1), (1, 0), (1, 0), 12),
        ((1, 0), (1, 0), (1, 0), 11),
        ((1, 1), (1, 0), (0, 0), 11),
        ((0, 0), (1, 0), (1, 0), 12),
        ((0, 0), (1, 0), (0, 1), 11),
        ((0, 1), (0, 0), (1, 0), 12),
        ((0, 1), (0, 0), (0, 1), 11),
    ]
    for h, k, binary, expected in cases:
        r = {(z, x): h[0], (z, y): h[1], (x, z): k[0], (y, z): k[1],
             (x, y): binary[0], (y, x): binary[1]}
        rows = []
        for letter in (x, y, z):
            rows.append([r.get(w[1:], 0) if w[0] == letter else 0 for w in words])
            rows.append([r.get(w[:2], 0) if w[2] == letter else 0 for w in words])
        assert len(words)-sp.Matrix(rows).rank() == expected


if __name__ == "__main__":
    cubic_dependencies()
    relations_and_resultant()
    linear_boundary()
    print("PASS cubic dependency, six-by-ten dual pairing, resultant, growth bound and linear boundary")
