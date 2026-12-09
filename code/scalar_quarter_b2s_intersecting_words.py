"""Native parent equations on the intersection of the two balanced singular planes."""
from itertools import product

import sympy as sp

from scalar_quarter_two_point_b2s_word_model import A, B, phases, word_model

h, l, c, r, e = sp.symbols("h l c r e")
SYMMETRIC = ("xx", "xz", "xw", "yy", "yz", "zw")
ALTERNATING = ("xy", "xz", "xw", "yz", "yw", "zw")


def parent_data(chart, ratio=r):
    if chart == "x":
        p, q = 1, h
    elif chart == "y":
        p, q = 0, 1
    else:
        raise ValueError(chart)
    phase_values = dict(zip(phases[:4], map(sp.sympify, (q, e*q, -p, -e*p))))
    words = {key: value.xreplace(phase_values).expand()
             for key, value in word_model("difference").items()}
    rows = {}
    for mark, other, lift, left, right in (("z", "w", l, 1, ratio), ("w", "z", c, ratio, sp.I)):
        for a, b in product("xyzw", repeat=2):
            rows[mark+a+b] = sp.expand(sum(
                coefficient*(left*words[mark+letter+a+b]-right*words[letter+mark+a+b])
                for letter, coefficient in (("x", p), ("y", q), (other, lift))))
    return rows, words


def native_pairing(words):
    basis = [(word, 1) for word in SYMMETRIC] + [(word, -1) for word in ALTERNATING]
    return {(j,k): sp.expand(words[a+b] + t*words[a+b[::-1]] +
                             s*words[a[::-1]+b] + s*t*words[a[::-1]+b[::-1]])
            for j, (a,s) in enumerate(basis) for k, (b,t) in enumerate(basis) if j < k}
