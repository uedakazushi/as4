#!/usr/bin/env python3
"""Exact singular rank-five boundary certificate.

The candidate is in Y and is a smooth point of X3, but its algebra has
exponential growth and its actual 14641 quadratic Frobenius dual is not
Koszul.  The growth proof uses a finite Diamond-lemma calculation, not a
finite Hilbert-function extrapolation.  The curve and its endpoint use
only Q(t), with lambda^2=L(t) and the etale branch lambda(0)=1.

Dependencies: Python 3, SymPy, the two named repository modules below.
"""
from fractions import Fraction as Q
from itertools import product
import json

import sympy as sp

from verify_moduli_singular_schur_candidate import candidate, rank
from verify_moduli_ternary_curvature import curvature, TRIPLES


def add(p, q, scale=Q(1)):
    out = p.copy()
    for word, value in q.items():
        out[word] = out.get(word, Q(0)) + scale * value
        if not out[word]:
            del out[word]
    return out


def multiply(p, q):
    out = {}
    for left, a in p.items():
        for right, b in q.items():
            out = add(out, {left + right: a * b})
    return out


def sandwich(p, left="", right=""):
    return {left + word + right: value for word, value in p.items()}


RULES = [
    ("ab", {}),
    ("bb", {"ba": Q(-1), "aa": Q(-1)}),
    ("ya", {"by": Q(1)}),
    ("aaa", {}),
    ("byb", {}),
    ("bayb", {"aayb": Q(-1)}),
]


def monomial_key(word):
    return len(word), tuple({"a": 0, "b": 1, "y": 2}[x] for x in word)


def normal_form(p):
    todo, answer = p.copy(), {}
    while todo:
        word = max(todo, key=monomial_key)
        coefficient = todo.pop(word)
        for leading, tail in RULES:
            position = word.find(leading)
            if position >= 0:
                todo = add(todo, sandwich(tail, word[:position],
                                          word[position + len(leading):]),
                           coefficient)
                break
        else:
            answer = add(answer, {word: coefficient})
    return answer


def derivation(p):
    # x=(a-b)/2, z=(a+b)/2; delta x=[y,z], delta y=[z,x],
    # delta z=-[x,y].  Sigma changes the signs of all three generators.
    delta = {"a": {"ya": Q(1), "ay": Q(-1)},
             "b": {"by": Q(1), "yb": Q(-1)},
             "y": {"ba": Q(1, 2), "ab": Q(-1, 2)}}
    out = {}
    for word, coefficient in p.items():
        for position, letter in enumerate(word):
            out = add(out, sandwich(delta[letter], word[:position],
                                     word[position + 1:]),
                      coefficient * (-1) ** position)
    return out


def verify_growth():
    ab = {"ab": Q(1)}
    r = {"aa": Q(1), "ba": Q(1), "bb": Q(1)}
    s = {"ya": Q(1), "by": Q(-1)}
    # Each added rule lies in the original three-relation ideal.
    a3 = add(add(sandwich(r, left="a"), sandwich(ab, right="a"), -1),
             sandwich(ab, right="b"), -1)
    byb = add(sandwich(ab, left="y"), sandwich(s, right="b"), -1)
    fourth = add(sandwich(r, right="yb"), sandwich(byb, left="b"), -1)
    assert a3 == {"aaa": Q(1)}
    assert byb == {"byb": Q(1)}
    assert fourth == {"bayb": Q(1), "aayb": Q(1)}
    for leading, tail in RULES:
        assert all(monomial_key(word) < monomial_key(leading) for word in tail)
    overlaps = []
    for i, (left, left_tail) in enumerate(RULES):
        for j, (right, right_tail) in enumerate(RULES):
            for length in range(1, min(len(left), len(right))):
                if left[-length:] != right[:length]:
                    continue
                difference = add(sandwich(left_tail, right=right[length:]),
                                 sandwich(right_tail, left=left[:-length]), -1)
                assert normal_form(difference) == {}
                overlaps.append(left + right[length:])
            if i != j:
                assert right not in left  # no inclusion ambiguities
    assert len(overlaps) == 17
    # Every concatenation of these equal-length blocks avoids every leading
    # word.  Checking individual blocks and all adjacent block pairs suffices:
    # the longest leading word has length four, and block length is three.
    blocks = ("yyy", "byy")
    for word in blocks + tuple(x + y for x in blocks for y in blocks):
        assert all(leading not in word for leading, _ in RULES)
    # The blocks are distinct and of equal length, so all 2^n products are
    # distinct normal words in degree 3n.  This is an all-degree certificate.
    for relation in (ab, r, s):
        assert normal_form(derivation(relation)) == {}
    theta = {"ab": Q(1, 2), "ba": Q(1, 2), "yy": Q(-1)}
    assert derivation(theta) == {}
    for letter in "aby":
        generator = {letter: Q(1)}
        inner = add(multiply(theta, generator), multiply(generator, theta), -1)
        assert derivation(derivation(generator)) == inner
    return {"field": "Q", "order": "degree-lex y>b>a",
            "rules": 6, "overlap_ambiguities_checked": overlaps,
            "inclusion_ambiguities": 0,
            "free_subalgebra_generators": ["y^3", "b*y^2"],
            "all_degree_lower_bound": "dim B_(3n) >= 2^n",
            "delta_preserves_three_relations": True,
            "delta_square_equals_inner_theta": True,
            "delta_theta_zero": True,
            "Ore_quotient": "A/(Z) = B[v;sigma,delta]/(v^2-Theta) = B + Bv"}


def verify_original_relations():
    _, R = candidate()
    def vector(terms):
        out = sp.zeros(16, 1)
        for word, coefficient in terms.items():
            out[4 * "vxyz".index(word[0]) + "vxyz".index(word[1])] += coefficient
        return out
    displayed = sp.Matrix.hstack(*map(vector, [
        {"vx": 1, "xv": 1, "yz": -1, "zy": 1},
        {"vy": 1, "yv": 1, "zx": -1, "xz": 1},
        {"vz": 1, "zv": 1, "xy": 1, "yx": -1},
        {"xx": 1, "xz": -1, "zx": 1},
        {"xy": 1, "yx": 1, "yz": 1, "zy": -1},
        {"vv": 1, "xx": 1, "yy": 1, "zz": 1},
    ]))
    assert rank(displayed) == rank(displayed.row_join(R)) == 6
    a, b, y = {"a": Q(1)}, {"b": Q(1)}, {"y": Q(1)}
    x = add(a, b, -1)
    x = {word: value / 2 for word, value in x.items()}
    z = {"a": Q(1, 2), "b": Q(1, 2)}
    z2 = multiply(z, z)
    m1 = add(multiply(x, x), add(multiply(x, z), multiply(z, x), -1), -1)
    m2 = add(add(multiply(x, y), multiply(y, x)),
             add(multiply(y, z), multiply(z, y), -1))
    assert add(z2, m1, -1) == {"ab": Q(1)}
    assert m2 == {"ya": Q(1), "by": Q(-1)}
    assert add({word: 4 * value for word, value in z2.items()},
               {"ab": Q(1)}, -1) == {"aa": Q(1), "ba": Q(1), "bb": Q(1)}
    return {"displayed_six_relation_space_equals_candidate": True,
            "change_of_variables": "a=x+z, b=z-x",
            "central_element": "Z=v^2+x^2+y^2-z^2",
            "central_quotient_horizontal_relations": ["ab", "a^2+ba+b^2", "ya-by"]}


def verify_curve():
    t, lam = sp.symbols("t lambda")
    cubic = {triple: sp.S.Zero for triple in TRIPLES}
    cubic[0, 0, 1] = sp.Integer(2)
    for triple in ((0, 0, 2), (1, 1, 2), (2, 2, 2)):
        cubic[triple] = t
    H = sp.diag(sp.Rational(1, 2), sp.Rational(1, 2), 1/t**2)
    K = curvature(cubic, H)
    alpha = (t**2-4)/(t**2-2)**2
    L = (t**2-2)**2/(4-t**2)
    h = sp.Matrix([0, 0, 4/(t*(4-t**2))])
    g = sp.Matrix([0, 0, 4*t/(4-t**2)])
    P = 4/(4-t**2)*sp.eye(3)
    d = 16/(4-t**2)**2
    f = lambda i, j: sp.Matrix([cubic[tuple(sorted((a, i, j)))] for a in range(3)])
    Fs = [sp.Matrix(3, 3, lambda i, j: cubic[tuple(sorted((a, i, j)))]) for a in range(3)]
    assert K == sp.diag(t**2/2-1, t**2/2-1, 1)
    assert sp.cancel(alpha*L+1) == 0
    assert (H*g-h).applyfunc(sp.cancel) == sp.zeros(3, 1)
    assert (sum((h[a]*Fs[a] for a in range(3)), sp.zeros(3))-P).applyfunc(sp.cancel) == sp.zeros(3)
    assert (H.inv()+L*K.inv()-P).applyfunc(sp.cancel) == sp.zeros(3)
    assert sp.cancel((g.T*H*g)[0]-d) == 0
    rows = [(0, 0), (0, 1), (1, 1), (2, 2)]
    columns = sp.Matrix([[H.inv()[i, j]]+[F[i, j] for F in Fs] for i, j in rows])
    minor = sp.factor(columns.det())
    assert minor == 4*t*(t**2-2)
    def top(word):
        count = word.count(0)
        w = [a-1 for a in word if a]
        if count == 4: return d
        if count == 3: return g[w[0]]
        if count == 2: return P[w[0], w[1]]
        if count == 1:
            position = word.index(0)
            w = [a-1 for a in word[position+1:]+word[:position]]
            return cubic[tuple(sorted(w))]+lam*sp.LeviCivita(*w)
        i, j, k, l = w
        return (f(i,j).T*H*f(k,l)+f(i,l).T*H*f(j,k)-f(i,k).T*H*f(j,l))[0]
    M = sp.Matrix(16, 16, lambda a, b: sp.cancel(top([a//4, a%4, b//4, b%4])))
    endpoint, _ = candidate()
    for i, coefficient in enumerate(M):
        denominator = sp.denom(coefficient)
        assert denominator.subs(t, 0) != 0
        assert coefficient.subs({t: 0, lam: 1}) == endpoint[i]
    assert L.subs(t, 0) == 1  # the lambda=1 branch is etale
    I = (0, 1, 2, 3, 5, 6)
    assert endpoint.extract(I, I).det() == 4
    return {"field": "Q(t), lambda^2=(t^2-2)^2/(4-t^2)",
            "source_four_column_minor": str(minor),
            "regular_top_coefficients_and_endpoint_equalities": 256,
            "endpoint_six_minor_rows": list(I), "endpoint_six_minor": 4,
            "conclusion": "candidate belongs to the irreducible Schur closure Y"}


def main():
    print(json.dumps({"status": "PASS", "relations": verify_original_relations(),
                      "growth_and_Ore_quotient": verify_growth(),
                      "degeneration": verify_curve(),
                      "consequence": "exponential growth, non-AS, non-Koszul; the actual quadratic dual is non-Koszul",
                      "scope": "The existing candidate verifier certifies the actual 14641 Frobenius dual and ranks mu=44, Theta=39."
                      }, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
