"""Verify the native hyperplane quartics and the two quadratic Ore extensions."""

from functools import lru_cache
from itertools import product

import sympy as sp


E, S, G, M, A, D1, D2 = sp.symbols("e s g m a d1 d2")
basis = [(), (0,), (1,), (0, 1)]


@lru_cache(maxsize=None)
def reduce_word(word):
    for pos in range(len(word)-1):
        pair = word[pos:pos+2]
        if pair == (0, 1):
            continue
        prefix, suffix = word[:pos], word[pos+2:]
        if pair[0] == pair[1]:
            return (E if pair == (0, 0) else -E) * reduce_word(prefix+suffix)
        return S*reduce_word(prefix+suffix) - reduce_word(prefix+(0, 1)+suffix)
    return sp.eye(4).col(basis.index(word))


def ore_identities(eps):
    kappa = -eps
    h = sp.sqrt(eps)
    one, x, y, xy = [sp.eye(4).col(i) for i in range(4)]
    zero = sp.zeros(4, 1)
    gens = [E*one, S*one, G*one, x, y]

    def multiply(left, right):
        result = zero.copy()
        for p, u in zip(left, basis):
            for q, v in zip(right, basis):
                result += p*q.subs(G, kappa**len(u)*G)*reduce_word(u+v)
        return result.applyfunc(sp.expand)

    def equals(left, right):
        assert (left-right).applyfunc(sp.expand) == zero

    def sigma_z(value):
        return sp.Matrix([eps**len(u)*p.subs(G, kappa*G) for p, u in zip(value, basis)])

    def sigma_t(value):
        images = [one, -h*y, h*x, -eps*(S*one-xy)]
        return sum((p.subs({E: kappa*E, S: kappa*S}, simultaneous=True)*v
                    for p, v in zip(value, images)), zero)

    def deriv(value):
        # d(xy) = eps*x*(-eps*g) = -kappa*g*x.
        images = [zero, zero, -eps*G*one, -kappa*G*x]
        return sum((p.subs(G, kappa*G)*v for p, v in zip(value, images)), zero)

    d = D1*(2*xy-S*one) if eps == 1 else (2*D1*E+D2*S)*one
    quadratic_z = -(A*E+M*S)*one
    quadratic_t = -d-M*G*one
    for u in gens:
        equals(sigma_z(sigma_z(u)), u)
        equals(deriv(deriv(u)), zero)
        equals(sigma_z(deriv(u))+deriv(sigma_z(u)), zero)
        equals(multiply(quadratic_z, u), multiply(u, quadratic_z))
        equals(multiply(quadratic_t, u), multiply(sigma_t(sigma_t(u)), quadratic_t))
        for v in gens:
            uv = multiply(u, v)
            equals(sigma_z(uv), multiply(sigma_z(u), sigma_z(v)))
            equals(sigma_t(uv), multiply(sigma_t(u), sigma_t(v)))
            equals(deriv(uv), multiply(sigma_z(u), deriv(v))+multiply(deriv(u), v))
    equals(sigma_z(quadratic_z), quadratic_z)
    equals(deriv(quadratic_z), zero)
    equals(sigma_t(quadratic_t), quadratic_t)


def native(eps, h):
    q = sp.eye(2)
    H = sp.Matrix([[0, h], [-h, 0]])
    k = H.inv()*q.T
    top = {}

    def orbit(word, value):
        for _ in range(4):
            assert sp.expand(top.setdefault(word, value) - value) == 0
            value *= eps if word[-1] == 3 else -eps
            word = (word[-1],)+word[:-1]

    a, m = 3, 5
    d = sp.Matrix([[0, 2], [-2, 0]]) if eps == 1 else sp.Matrix([[1, 2], [2, -1]])
    for i, j in product(range(2), repeat=2):
        orbit((i, j, 3, 3), q[i, j])
        orbit((i, 3, j, 3), k[i, j])
    orbit((0, 2, 2, 2), 1)
    cube = [a, m, m, 0, m, 0, 0, m]
    for ijk, value in enumerate(cube):
        orbit((ijk//4, ijk//2 % 2, ijk % 2, 2), value)
    for i, j, k, ell in product(range(2), repeat=4):
        orbit((i, j, k, ell), q[i, j]*d[k, ell]+d[i, j]*q[k, ell])
    pairs = list(product(range(4), repeat=2))
    matrix = sp.Matrix([[top.get(left+right, 0) for right in pairs] for left in pairs])
    rel = sp.zeros(16, 6)
    rel[0, 0], rel[5, 0] = 1, 1
    rel[2, 1], rel[8, 1] = 1, -eps
    rel[10, 2], rel[0, 2], rel[1, 2], rel[4, 2] = 1, a, m, m
    rel[12, 3], rel[7, 3] = 1, h
    rel[13, 4], rel[3, 4] = 1, -h
    for i, j in product(range(2), repeat=2):
        rel[4*i+j, 5] = d[i, j]
    rel[15, 5], rel[6, 5], rel[9, 5] = 1, m, -eps*m
    assert matrix.rank() == rel.row_join(matrix).rank() == 6
    letters = sp.eye(4)
    insert = sp.kronecker_product(rel, letters).row_join(sp.kronecker_product(letters, rel))
    assert insert.rank() == 44


def main():
    for eps in (1, -1):
        ore_identities(eps)
        for h in (sp.sqrt(eps), -sp.sqrt(eps)):
            native(eps, h)
    print("PASS cubic non-eigenlines: native quartic relations, both Ore maps and normal quadratic ideals over the full coefficient ring")


if __name__ == "__main__":
    main()
