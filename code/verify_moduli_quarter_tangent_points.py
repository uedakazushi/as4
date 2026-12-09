"""Mixed-rank-two primitive fourth roots: tangent specializations and swapped secant."""
from itertools import product
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from moduli_tangent import build_tangent_data
from semisimple_fourth_root_two_planes import COEFFICIENTS, EVEN, K, ODD, X
from semisimple_fourth_root_two_planes_mixed_rank import mixed, z
from verify_moduli_quarter_secants import relation

PURE = tuple(X[j] for j in (0, 1, 6, 29, 30, 31))
WORDS = tuple("".join(word) for word in product("abcd", repeat=4))


def rank(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(sp.QQ_I).rank()


def tangent_ranks(rel, derivatives, expected):
    data = build_tangent_data(rel, derivatives, coefficient_domain=sp.QQ.algebraic_field(sp.I))
    theta, orbit, parameters = (data[key] for key in ("theta", "orbit", "parameters"))
    saturated = orbit.row_join(parameters)
    assert (theta*saturated).applyfunc(sp.expand).is_zero_matrix
    assert tuple(map(rank, (data["mu"], theta, orbit, parameters, saturated))) == expected


def top(coefficients):
    return {w: sp.expand(COEFFICIENTS[w].subs(coefficients)) if w in COEFFICIENTS else 0 for w in WORDS}


def pencil(sign, r):
    vectors = sp.eye(4)
    p = vectors[:, 0] + vectors[:, 3]
    q = vectors[:, 1] + r**2*vectors[:, 2]
    values = dict(zip(PURE, (sp.I*r**2, 0, 1, 1, 0, sp.I*r**2)))
    for block, prescribed in ((K, p*q.T+q*p.T), (ODD[:4, 4:], sign*(sp.I*p*q.T+q*p.T))):
        for entry, value in zip(block, prescribed):
            coefficient, = entry.free_symbols
            values[coefficient] = value/entry.coeff(coefficient)
    return values


def tangent_points():
    r = sp.Symbol("r", nonzero=True)
    basis = sp.Matrix([[1, 1], [r, -r]])
    g = sp.diag(basis.inv(), sp.diag(1, -1)*basis.T)
    # Rows are the output words, columns the original letters of a monomial.
    letter_matrices = [[(old, g[new, old]) for old in range(4) if g[new, old]]
                       for new in range(4)]
    A = -sp.I*(r**4-1)/(8*r**4)
    B = (1-sp.I)*(r**4+1)/(8*r**4)
    D = (r**4-1)/(8*r**4)
    discriminant = sp.factor(B**2-2*A*D)
    assert discriminant == -sp.I/(8*r**4)
    factor = 2*sp.I/discriminant
    pure = (A, B, D, factor*D, factor*B, factor*A)
    for sign in (1, -1):
        values = pencil(sign, r)
        native = top(values)
        _, _, standard = mixed(0, 0)
        standard = {key: value.subs(z, sign) for key, value in standard.items()}
        target = top({**standard, **dict(zip(PURE, pure))})
        for word in WORDS:
            image = sum(sp.prod(scale for _, scale in term)
                        * native["".join("abcd"[j] for j, _ in term)]
                        for term in product(*(letter_matrices["abcd".index(c)] for c in word)))
            assert sp.cancel(image/r-target[word]) == 0
        f, m, _ = mixed(1, 0)
        at_zero = {z: sign*sp.I, **dict(zip(PURE, (0, 0, 1, 1, 0, 0)))}
        endpoint = {key: sp.sympify(value).subs(r, 0) for key, value in values.items()}
        assert EVEN.subs(endpoint) == f.subs(at_zero) and ODD.subs(endpoint) == m.subs(at_zero)
        tangent_ranks(relation(f.subs(at_zero), m.subs(at_zero)), [], (44, 44, 15, 0, 15))


def swapped_secant():
    f, m, coefficients = mixed(0, 1)
    pure = dict(zip(PURE, (0, 1, 0, 0, -2*sp.I, 0)))
    at_one = {**pure, z: 1}
    rel = relation(f.subs(at_one), m.subs(at_one))
    t = sp.Symbol("t", nonzero=True)
    H = sp.diag(t, 1, 1, t)
    twist = sp.kronecker_product(sp.eye(4), H.inv())*rel
    tangent_ranks(rel, [twist.diff(t).subs(t, 1)], (44, 45, 14, 1, 15))
    at = lambda sign: top({**pure, **{k: v.subs(z, sign) for k, v in coefficients.items()}})
    native, other = at(1), at(-1)
    weights = dict(zip("abcd", (1, 0, 0, 1)))
    for w in WORDS:
        # H acts with homological determinant t^2. The other component of
        # the automorphism group negates c,d; its twisted quartic is z=-1.
        assert not native[w] or sum(weights[c] for c in w) == 2
        assert other[w] == (-1)**sum(w[j] in "cd" for j in (1, 3))*native[w]
        eigenvalue = sp.I if w[0] in "ab" else -sp.I
        assert sp.expand(native[w] + eigenvalue*native[w[1:]+w[:1]]) == 0


if __name__ == "__main__":
    tangent_points()
    swapped_secant()
    print("PASS: both tangent points in the resonant components, and swapped secant torus component")
