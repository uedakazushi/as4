"""The three lifts with a top linear in p in the (2,1)+1 chart."""
from itertools import product
import sympy as sp

from verify_scalar_minus_zero_rank_five_mixed_xp import native_mixed, values
from verify_scalar_minus_zero_rank_five_nil_three import signs

a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u = values
unknowns = [a, b, c, d, f, g, h, i, k, l, m, o, p, r, u]
horizontal = [0, 1, 3]


def cut(beta, epsilon):
    extra = sp.diag(0, beta, 0, epsilon)
    gram, _, axis, _ = native_mixed(extra)
    assert list(axis) == [0, 0, n, 0, q, s]
    gram = gram.subs({n: 0, q: 0, s: 0})
    forms = [sp.zeros(4) for _ in range(5)]
    for form, (v, w) in zip(forms, [(0, 0), (0, 1), (0, 3), (1, 3), (2, 3)]):
        form[v, w] = form[w, v] = 1
    forms.append(extra)
    words = list(product(range(4), repeat=2))
    basis = sp.Matrix([[form[v, w] for form in forms] for v, w in words])
    even = basis*gram*basis.T

    def tensor(v, w, x, y):
        word = (v, w, x, y)
        odd = sum((-1)**pos*signs.get(word[:pos]+((2 if ch == 0 else 3),)+word[pos+1:], 0)
                  for pos, ch in enumerate(word) if ch in (0, 3))
        return even[4*v+w, 4*x+y]+even[4*v+y, 4*w+x]-even[4*v+x, 4*w+y]+odd

    full = sp.Matrix([[tensor(v, w, x, y) for x, y in words] for v, w in words])
    pp = [4*v+w for v, w in words if 2 in (v, w)]
    hh = [4*v+w for v, w in product(horizontal, repeat=2)]
    assert full[pp, pp].is_zero_matrix and full[10, :].is_zero_matrix
    F = full[[8+v for v in horizontal], hh]
    assert F == sp.Matrix([[0, 0, e, 0, 0, j-1, -e, -j-1, 0],
                           [0, 0, j+1, 0, 0, beta*t, 1-j, -beta*t, 0],
                           [e, j-1, 0, j+1, beta*t, 0, 0, 0, epsilon*t]])
    assert full[[4*v+2 for v in horizontal], hh] == sp.diag(-1, -1, 1)*F
    return F, full[hh, hh], gram


def system(data, E, J, T):
    F, horizontal_block, _ = data
    subs = {e: E, j: J, t: T}
    kernel = sp.Matrix.hstack(*F.subs(subs).nullspace())
    assert kernel.cols == 6
    return kernel.T*horizontal_block.subs(subs)*kernel


def check():
    z = sp.Symbol("z")
    for beta, epsilon in [(0, 1), (1, 0), (1, 1)]:
        data = cut(beta, epsilon)
        for tt in ((0, 1) if not beta else (0,)):
            eqs = system(data, 0, z, tt)
            assert sp.cancel(eqs[4]-2*(d*z+2)/(z-1)) == 0
            assert sp.cancel(eqs[9]+4*(d*z+z**2+1)/(z**2-1)) == 0
            eqs = system(data, 0, 0, tt)
            assert any(not coeff.free_symbols and coeff != 0 for coeff in eqs)
        if beta:
            eqs = system(data, z, 0, 1)
            for idx, expected in [(3, c+h*z-h-o*z+z-1), (4, c+2*h*z+i*z**2+i*z-o*z-2),
                                  (9, -c+h*z+h-2*i*z+o*z-z+3),
                                  (15, -(c-d-o*z+r*z-2)), (16, -c-d*z+o*z+r*z**2+2)]:
                denom = z+1 if idx in (3, 9, 15) else z*(z+1)
                assert sp.cancel(eqs[idx]*denom-2*expected) == 0
            polys = [sp.cancel(eqs[idx]*denom) for idx, denom in [(3, z+1), (4, z*(z+1)), (9, z+1)]]
            first, _ = sp.linear_eq_to_matrix(polys, [c, h, i])
            assert sp.factor(first.det()) == -16*z*(z+1)**2
            assert all(sp.cancel(poly.subs({c: o*z+1-z, h: 0, i: 1/z})) == 0 for poly in polys)
            assert 4 in list(system(data, 0, 0, 1))
        for tt in ((0, 1) if not beta else (0,)):
            M, rhs = sp.linear_eq_to_matrix(list(system(data, 1, 0, tt)), unknowns)
            if not beta:
                assert (M.rank(), M.row_join(rhs).rank()) == (12, 13)
                continue
            solution = (0, 0, c, d, 0, 0, 0, 1, 0, 0, 0, -1, 0, 0, 0)
            assert sp.linsolve((M, rhs), unknowns) == sp.FiniteSet(solution)
            G = data[2].subs(dict(zip(unknowns, solution))).subs({e: 1, j: 0, t: 0})
            assert G.det() == -1
            A, B, D, K, L = sp.symbols("A B D K L")
            change = sp.Matrix([[A**2, 2*A*B, 0, 0, 0, B**2], [0, A**2, 0, 0, 0, B*A],
                                [0, 0, A*L, B*L, D*L, 0], [0, 0, 0, A*L, K*L, 0],
                                [0, 0, 0, 0, A*L, 0], [0, 0, 0, 0, 0, A**2]])
            moved = change*G*change.T/(A**3*L)
            assert sp.cancel(moved[0, 2]-c-B*d/A-D/A-B**2/A**2) == 0
            assert sp.cancel(moved[0, 3]-d-(2*B+K)/A) == 0


if __name__ == "__main__":
    check()
    print("PASS: native horizontal contractions, all affine systems, two PBW presentations and stabilizers")
