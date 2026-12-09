"""Recover the F_h relations from (TT3) and verify its four PBW overlaps."""

from functools import cache
from itertools import combinations

import sympy as sp
from verify_cy_zero_commutators_curvilinear_two_two_complete import setup


def verify():
    x, g, *_, schur, original = setup()
    half = sp.Rational(1, 2)
    h = sp.Symbol("h")
    point = dict.fromkeys(x, 0)
    point.update(
        {
            g: -sp.Rational(1, 8),
            x[9]: 1,
            x[14]: -sp.Rational(1, 16),
            x[17]: -1,
            x[18]: sp.Rational(1, 16),
            x[19]: h,
        }
    )
    assert schur.subs(point) == sp.zeros(6)
    relations = original.subs(point)
    terms = {
        "ac": {"ca": -1, "da": 8, "bc": half, "db": -8 * h},
        "ab": {"ba": 1, "bb": -half},
        "ad": {"da": -1, "db": -half},
        "cb": {"bc": -1, "db": 8},
        "cd": {"dc": 1, "dd": -8},
        "bd": {"db": -1},
    }

    def index(pair):
        return 4 * "abcd".index(pair[0]) + "abcd".index(pair[1])

    # The six leading-word rows are a constant unit minor over Q[h].
    leading = relations.extract([index(word) for word in terms], range(6))
    assert leading.det() and not leading.det().free_symbols
    expected = sp.zeros(16, 6)
    for j, (word, replacements) in enumerate(terms.items()):
        expected[index(word), j] = 1
        for new, coefficient in replacements.items():
            assert tuple(map("dbca".index, new)) < tuple(map("dbca".index, word))
            expected[index(new), j] = -coefficient
    assert (relations - expected * leading).applyfunc(sp.expand) == sp.zeros(16, 6)

    def reduce_pair(word, i):
        result = {}
        for new, factor in terms[word[i : i + 2]].items():
            for basis_word, c in normal(word[:i] + new + word[i + 2 :]).items():
                result[basis_word] = sp.expand(result.get(basis_word, 0) + factor * c)
        return {w: c for w, c in result.items() if c}

    @cache
    def normal(word):
        for i in range(len(word) - 1):
            if word[i : i + 2] in terms:
                return reduce_pair(word, i)
        return {word: 1}

    displayed = {
        "acb": {"bca": 1, "dbb": -8 * h},
        "acd": {"dca": 1, "dda": -16, "dbc": -1, "ddb": 8 * h - 8},
        "abd": {"dba": 1},
        "cbd": {"dbc": 1},
    }
    for triple in combinations("acbd", 3):
        word = "".join(triple)
        assert reduce_pair(word, 0) == reduce_pair(word, 1) == displayed[word], word
    print(
        "PASS F_h: constant leading minor, six original relations, four universal overlaps"
    )


if __name__ == "__main__":
    verify()
