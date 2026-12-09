"""Exact presentation checks for TERMINAL_FAMILY_PRESENTATIONS.tex (2026-12-01).

Run from the repository root: python3 code/verify_terminal_family_presentations.py
Requires SymPy.  No certificates, external assets, or floating-point arithmetic.

The source relations below are transcribed independently from (OS1), (RO3),
(EB1), and (FB1), then compared with (CO) after the substitutions in (CO1).
There are ten source templates: OS1, RO3, two EB1 rows, and six FB1 rows.
Each comparison includes every fourth root and every cyclotomic embedding.
The further cyclic relabellings of OS1 follow by relabelling both sides alike.

These checks establish relation-space and matrix identities only.  They do
not establish AS regularity, Koszulity, the complete automorphism group, or
the identification of the TC exterior-square character with hdet.  Those
claims require the proofs cited in the manuscript.
"""

from math import gcd

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def cyclotomic_field(order):
    x = sp.Symbol("x")
    field = sp.QQ.alg_field_from_poly(sp.Poly(sp.cyclotomic_poly(order, x), x))
    return field, field.unit


def relation_matrix(rows, field, alphabet="abcd"):
    words = [x + y for x in alphabet for y in alphabet]
    data = [[field.convert(row.get(word, 0)) for word in words] for row in rows]
    return DomainMatrix(data, (len(rows), len(words)), field)


def same_rowspace(left, right, field, expected_rank, label, alphabet="abcd"):
    a, pa = relation_matrix(left, field, alphabet).rref()
    b, pb = relation_matrix(right, field, alphabet).rref()
    assert len(pa) == len(pb) == expected_rank, (label, "rank", pa, pb)
    assert a.to_dense() == b.to_dense(), (label, "relation spaces differ")


def substitute(rows, images):
    """images[new letter] = (scalar, old letter), preserving word order."""
    result = []
    for row in rows:
        transformed = {}
        for word, value in row.items():
            c, x = images[word[0]]
            d, y = images[word[1]]
            transformed[x + y] = transformed.get(x + y, 0) + value * c * d
        result.append(transformed)
    return result


def co_relations(rho, lam, kappa, e):
    return [
        {"bb": 1, "dd": 1, "aa": e},
        {"bd": 1, "db": rho**2, "cc": 1},
        {"cd": 1, "dc": rho},
        {"ab": 1, "ba": -lam},
        {"ac": 1, "ca": -lam * kappa},
        {"ad": 1, "da": -lam * kappa**2},
    ]


def os1(z, r):
    # SEMISIMPLE_DIRECT323_SIMPLE_ORDER16.tex, (OS1), in its original order.
    return [
        {"bd": 1, "db": r**-2, "cc": 1},
        {"cd": 1, "dc": r}, {"bb": 1, "dd": 1},
        {"ab": 1, "ba": -(z**5)},
        {"ac": 1, "ca": z * r},
        {"ad": 1, "da": z**5 * r**-2},
    ]


def ro3(z, r):
    # SEMISIMPLE_DIRECT325_REPEATED_ORDER16.tex, (RO3).
    return [
        {"bb": 1, "cd": 1, "dc": r**-2},
        {"bd": 1, "db": r}, {"cc": 1, "dd": 1},
        {"ab": 1, "ba": -z * r},
        {"ac": 1, "ca": -(z**5)},
        {"ad": 1, "da": z**5 * r**-2},
    ]


def eb1(u, delta, r):
    # SEMISIMPLE_EIGHTH_ROOT_BINARY_PLANE_COMPLETE.tex, (EB1).
    return [
        {"bd": 1, "db": r**2, "cc": 1},
        {"bc": 1, "cb": r}, {"bb": 1, "dd": 1},
        {"ab": 1, "ba": -u * r**2},
        {"ac": 1, "ca": -delta / r},
        {"ad": 1, "da": u},
    ]


def fb1(alpha, beta, r, e):
    # SEMISIMPLE_FOURTH_ROOT_BINARY_PLANE_COMPLETE.tex, (FB1).
    return [
        {"bb": 1, "dd": 1, "aa": e},
        {"bd": 1, "db": r**2, "cc": 1},
        {"cd": 1, "dc": r},
        {"ab": 1, "ba": -alpha},
        {"ad": 1, "da": alpha * r**2},
        {"ac": 1, "ca": -beta * r},
    ]


def verify_co_substitutions():
    cases = [("OS1", 16, None, 0), ("RO3", 16, None, 0)]
    cases += [("EB1", 8, d, 0) for d in (3, 7)]
    cases += [("FB1", 4, j, e) for j, es in
              ((0, (0, 1)), (2, (0,)), (3, (0,)), (4, (0, 1))) for e in es]
    fields = {n: cyclotomic_field(n) for n in (4, 8, 16)}
    total = 0
    for family, order, row, e in cases:
        field, zeta = fields[order]
        count = 0
        for power in range(1, order):
            if gcd(power, order) != 1:
                continue
            t = zeta**power
            for root in range(4):
                r = zeta**((order // 4) * root)
                images = {x: (1, x) for x in "abcd"}
                if family == "OS1":
                    source = os1(t, r)
                    params = r, t**5, -(t**-4) * r, e
                elif family == "RO3":
                    source = ro3(t, r)
                    params = r, t**5, t**-4 * r, e
                    images.update(b=(1, "c"), c=(1, "b"))
                elif family == "EB1":
                    delta = t**row
                    source = eb1(t, delta, r)
                    params = r**-1, -t, -delta / (t * r), e
                    images.update(b=(1, "d"), c=(r, "c"), d=(1, "b"))
                else:
                    alpha, beta = {0: (1, t), 2: (t, 1),
                                   3: (t, -1), 4: (-1, t)}[row]
                    source = fb1(alpha, beta, r, e)
                    params = r, alpha, beta * r / alpha, e
                label = family, row, e, power, root
                params = tuple(field.convert(value) for value in params)
                rho, lam, kappa, eps = params
                assert rho**4 == kappa**4 == field.one and lam != field.zero, label
                assert eps * (lam**2 - field.one) == (
                    eps * (kappa**2 + rho**2)) == field.zero, label
                same_rowspace(source, substitute(co_relations(*params), images),
                              field, 6, label)
                count += 1
        total += count
        print(f"PASS: {family}, row={row}, e={e}: "
              f"{count} exact relation-space comparisons over Q(zeta_{order}).")
    assert len(cases) == 10 and total == 144
    return total


def verify_d_rho_twist():
    field, i = cyclotomic_field(4)
    d1 = [{"bb": 1, "dd": 1}, {"bd": 1, "db": 1, "cc": 1},
          {"cd": 1, "dc": 1}]
    for j in range(4):
        rho = i**j
        diagonal = {"b": rho**2, "c": rho**-1, "d": field.one}
        same_rowspace(d1, substitute(d1, {x: (v, x) for x, v in diagonal.items()}),
                      field, 3, ("D1 automorphism", j), "bcd")
        # Right twist: R(D1^g)=(id tensor g^{-1})R(D1).
        twisted = [{word: field.convert(value) / diagonal[word[1]]
                    for word, value in row.items()}
                   for row in d1]
        drho = [{"bb": 1, "dd": 1}, {"bd": 1, "db": rho**2, "cc": 1},
                {"cd": 1, "dc": rho}]
        new_generators = {"b": (1, "b"), "c": (rho, "c"), "d": (rho, "d")}
        same_rowspace(twisted, substitute(drho, new_generators), field, 3,
                      ("D_rho right twist", j), "bcd")
    print("PASS: D_rho right-twist relation identity for all four rho.")


def verify_tc_matrices():
    # SCALAR_QUARTER_THREE_COMMUTATORS_COMPLETE.tex, (QR1), (QR4), (QR5).
    # The hdet interpretation of the exterior-square character uses that proof.
    s, r = sp.symbols("s r", nonzero=True)
    diagonal = sp.diag(s, s*r, s*r**2, s*r**3)
    flip = sp.zeros(4)
    for n in range(4):
        flip[n, 3-n] = 1

    def word(a, b):
        v = sp.zeros(16, 1)
        v[4*a+b] = 1
        return v

    q0 = (word(0, 2)+word(2, 0))/2-word(1, 1)
    q2 = (word(1, 3)+word(3, 1))/2-word(2, 2)
    q = sp.Matrix.hstack(q0, q2)
    d2 = sp.kronecker_product(diagonal, diagonal)
    f2 = sp.kronecker_product(flip, flip)
    q_diagonal = sp.diag(s**2*r**2, s**2*r**4)
    q_flip = sp.Matrix([[0, 1], [1, 0]])
    assert d2*q == q*q_diagonal and f2*q == q*q_flip
    assert sp.factor(q_diagonal.det()) == s**4*r**6 and q_flip.det() == -1

    # Original QR1 relations, as columns in V tensor V.
    relations = sp.Matrix.hstack(
        word(0, 1)-word(1, 0), word(1, 2)-word(2, 1), word(2, 3)-word(3, 2),
        word(2, 0)+sp.I*word(0, 2)-(1+sp.I)*word(1, 1),
        word(3, 1)-sp.I*word(1, 3)-(1-sp.I)*word(2, 2),
        word(3, 0)+word(0, 3)-2*word(1, 2))
    on_relations = sp.zeros(6)
    for row, col, value in [(2, 0, -1), (1, 1, -1), (0, 2, -1),
                            (4, 3, sp.I), (3, 4, -sp.I), (5, 5, 1), (1, 5, 2)]:
        on_relations[row, col] = value
    assert sp.simplify(f2*relations-relations*on_relations) == sp.zeros(16, 6)
    weights = sp.diag(*(s**2*r**n for n in [1, 3, 5, 2, 4, 3]))
    assert sp.simplify(d2*relations-relations*weights) == sp.zeros(16, 6)
    assert (diagonal*flip)**2 == s**2*r**3*sp.eye(4)
    assert sp.simplify(sp.I*diagonal**4/(s**4*r**6)) == (
        sp.I*sp.diag(r**-6, r**-2, r**2, r**6))
    assert sp.simplify(sp.I*(diagonal*flip)**4/(-s**4*r**6)) == -sp.I*sp.eye(4)
    print("PASS: TC relation-plane actions, exterior-square characters, "
          "and Nakayama-formula matrix substitutions.")


def main():
    total = verify_co_substitutions()
    verify_d_rho_twist()
    verify_tc_matrices()
    print(f"PASS: 10 source templates / {total} exact CO comparisons, "
          "D_rho and TC matrix identities. AS regularity is not tested here.")


if __name__ == "__main__":
    main()
