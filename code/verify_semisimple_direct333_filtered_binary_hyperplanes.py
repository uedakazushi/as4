"""Solve the cubic and quartic corrections to the two hyperplane normal forms."""

from itertools import product

import sympy as sp

from verify_semisimple_direct330_balanced_involution22 import J as ALT


def cyclic_quartic(eps):
    words = {}
    coefficients = []
    for word in product(range(2), repeat=4):
        if word in words:
            continue
        orbit = [word[i:]+word[:i] for i in range(4)]
        scalar = 0
        if (-eps)**len(set(orbit)) == 1:
            scalar = sp.Symbol(f"f{len(coefficients)}")
            coefficients.append(scalar)
        for turn, member in enumerate(orbit):
            words[member] = (-eps)**turn * scalar
    return sp.Matrix(4, 4, lambda ij, kl: words[ij//2, ij % 2, kl//2, kl % 2]), coefficients


def matrices(eps, h, isolated):
    if isolated:
        H = sp.Matrix([[0, 1], [-eps, 0]])
        z_graph = sp.diag(sp.I, -sp.I)*H
    else:
        H = sp.diag(h, eps/h)
        z_graph = sp.diag(1, -1)*H
    q = H.inv()*ALT
    k = -z_graph.inv()*q.T
    return q, k, z_graph


def shear(q, k, eps):
    def entry(index, ell):
        i, j, n = index//4, index//2 % 2, index % 2
        return q[i, j]*int(n == ell) + k[i, n]*int(j == ell) - eps*q[j, n]*int(i == ell)
    return sp.Matrix(8, 2, entry)


def check_fiber(eps, h, cubic_dim, quartic_dim, extra_rows, isolated=False):
    q, k, z_graph = matrices(eps, h, isolated)
    p = sp.Matrix.hstack(*q.reshape(4, 1).T.nullspace())
    c = sp.symbols("c:8")
    direct = sp.Matrix(4, 2, lambda ij, m: c[2*ij+m])
    rotated = sp.Matrix(4, 2, lambda ij, m: c[4*m+ij])
    first = p.T * (direct - eps*rotated*z_graph.T)
    first_matrix, _ = sp.linear_eq_to_matrix(list(first), c)
    translations = shear(q, k, eps)
    assert translations.rank() == 2
    assert (first_matrix*translations).applyfunc(sp.expand) == sp.zeros(first_matrix.rows, 2)
    kernel = first_matrix.nullspace()
    assert len(kernel) == cubic_dim
    if extra_rows is not None:
        representatives = sp.Matrix.hstack(translations, *[sp.eye(8).col(i) for i in extra_rows])
        assert representatives.rank() == cubic_dim
        assert (first_matrix*representatives).applyfunc(sp.expand) == sp.zeros(first_matrix.rows, cubic_dim)
    free = sp.symbols(f"u:{len(kernel)}")
    representative = sp.Matrix.hstack(*kernel)*sp.Matrix(free)
    rotated = rotated.subs(dict(zip(c, representative)))
    quartic, variables = cyclic_quartic(eps)
    target = p.T * (quartic - rotated*(-eps*k).inv()*rotated.T) * p
    coefficients, rhs = sp.linear_eq_to_matrix(list(target), variables)
    assert len(variables) - coefficients.rank() == quartic_dim
    for left in coefficients.T.nullspace():
        assert sp.expand((left.T*rhs)[0]) == 0


def check_shear_and_resonances():
    h = sp.Symbol("h", nonzero=True)
    for eps in (-1, 1):
        q, k, z_graph = matrices(eps, h, False)
        shift = shear(q, k, eps)
        for col in range(2):
            entries = [sp.fraction(sp.cancel(value))[0] for value in shift.col(col)]
            assert sp.Poly(sp.gcd_list(entries), h).degree() == 0
        j1, j2 = z_graph[0, 0], z_graph[1, 1]
        products = [eps*j1, eps*j2, eps*j1**2*j2, eps*j1*j2**2]
        roots = set().union(*(sp.solve(value - 1, h) for value in products))
        assert roots == {-1, eps}

        # Obtain the shear directly from the signed cyclic quartic, with z=2.
        core = {}
        for i, j in product(range(2), repeat=2):
            for word, scalar in [((i, j, 2, 2), q[i, j]), ((i, 2, j, 2), k[i, j])]:
                for _ in range(4):
                    assert sp.cancel(core.setdefault(word, scalar) - scalar) == 0
                    word = (word[-1],) + word[:-1]
                    scalar *= -eps
        for i, j, m in product(range(2), repeat=3):
            for ell in range(2):
                word = [i, j, m, 2]
                scalar = 0
                for pos in range(3):
                    if word[pos] == ell:
                        lifted = word.copy()
                        lifted[pos] = 2
                        scalar += core[tuple(lifted)]
                assert sp.cancel(scalar-shift[4*i+2*j+m, ell]) == 0


def main():
    check_shear_and_resonances()
    check_fiber(1, sp.Integer(1), 3, 3, [0])
    check_fiber(1, sp.Integer(-1), 3, 3, [7])
    check_fiber(1, sp.I, 2, 1, [])
    check_fiber(1, -sp.I, 2, 1, [])
    check_fiber(-1, sp.Integer(-1), 4, 2, [0, 7])
    check_fiber(-1, sp.Integer(1), 2, 2, [])
    check_fiber(1, None, 2, 1, [], isolated=True)
    check_fiber(-1, None, 3, 2, None, isolated=True)
    # The four primitive eighth roots have p = -h**2 = +/-i. For them cubic
    # corrections vanish up to the shear; the pure kernel is checked in 331.
    print("PASS filtered hyperplanes: free shears, full exceptional cubic spaces, all quartic obstructions and resonance roots")


if __name__ == "__main__":
    main()
