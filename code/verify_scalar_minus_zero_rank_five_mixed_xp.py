"""Thirteen lifts for the (2,1)+1 chart, including all four xp lifts."""
from itertools import combinations_with_replacement

import sympy as sp

from verify_scalar_minus_zero_rank_five_nil_three import index, pairs, signs, skew, values

a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u = values


def native_mixed(extra):
    forms = [sp.zeros(4) for _ in range(5)]
    for form, (left, right) in zip(forms, [(0, 0), (0, 1), (0, 3), (1, 3), (2, 3)]):
        form[left, right] = form[right, left] = 1
    forms.append(extra)
    basis = sp.Matrix([[form[v, w] for form in forms] for v, w in pairs])

    def odd(word):
        return sum((-1)**pos*signs.get(word[:pos]+((2 if ch == 0 else 3),)+word[pos+1:], 0)
                   for pos, ch in enumerate(word) if ch in (0, 3))

    mixed = sp.Matrix([[sp.Rational(odd((v, w, y, z))+odd((w, v, y, z)), 2)
                        for y, z in skew] for v, w in pairs])
    rows = list(basis.T.rref()[1])
    reduced = basis[rows, :].inv()*mixed[rows, :]
    assert basis*reduced == mixed and reduced.rank() == 5 and reduced[:, 5].is_zero_matrix
    gram = sp.zeros(6)
    for coeff, (row, col) in zip(values, combinations_with_replacement(range(6), 2)):
        gram[row, col] = gram[col, row] = coeff
    schouten = basis*gram*basis.T

    def entry(v, w, y, z):
        return schouten[index[tuple(sorted((v, w)))], index[tuple(sorted((y, z)))]]

    curve = sp.Matrix([[entry(v, z, w, y)-entry(v, y, w, z) for y, z in skew] for v, w in skew])
    E = reduced[:5, :5]
    coupling = curve[:5, :5]*E.inv()
    residual = gram[5, :].col_join((E.T-coupling*gram[:5, :5]).row_join(-coupling*gram[:5, 5]))
    return gram, reduced, curve[:, 5], residual


def four_charts():
    for beta in (0, 1):
        for epsilon in (0, 1):
            extra = sp.diag(0, beta, 0, epsilon)
            extra[0, 2] = extra[2, 0] = 1
            G, O, axis, M = native_mixed(extra)
            assert list(axis) == [-r, -t, n-epsilon*u, 0, q, s]
            subs = {r: 0, t: 0, n: epsilon*u, q: 0, s: 0}
            M = M.subs(subs).applyfunc(sp.expand)
            assert list(M[0, :]) == [f, k, o, 0, 0, u]
            assert M[4, 4] == -j**2
            assert list(M[4, :].subs(j, 0)) == [beta*e*u, 0, beta*epsilon*u**2-1, 0, 0, 0]
            if beta and epsilon:
                for sign in (1, -1):
                    exceptional(M, sign)
            M = M.subs({u: 0, f: 0, k: 0, j: 0})
            assert sp.expand(M[1, 4]-e*(i-beta*o)/2+1) == 0
            assert M[2, 3] == -e*i+i*o+1
            assert [M[2, 0], M[2, 1], M[3, 4], M[5, 4]] == [
                -b*e+b*o, -e*g+g*o, -e*m/2, -e*p/2]
            subs.update({r: 0, t: 0, n: 0, q: 0, s: 0, u: 0, j: 0, f: 0,
                         k: 0, b: 0, g: 0, m: 0, p: 0, a: 0, l: 0, d: e*h/o})
            ideal = sp.groebner([i*(e-o)-1, e*(i-beta*o)-2], e, i, o, h, c, domain=sp.QQ)
            for expr in M[:, [0, 1, 3, 4, 5]].subs(subs):
                assert ideal.reduce(sp.fraction(sp.cancel(expr))[0])[1] == 0
            assert sp.factor(G.subs(subs).det()) == -e**2*i**2*o**2
            expected = sp.Matrix([[0, 0, 0, 0, 2, 0], [0, 0, -1, 0, 0, 0],
                                  [1, 0, 0, -1, 0, 0], [0, 1, 0, 0, 0, 0],
                                  [-1, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0]])
            assert O == expected
            assert ideal.reduce(sp.expand(e*(i+beta*o)-2*i*o))[1] == 0
            check_group(G.subs(subs), beta)


def exceptional(M, eta):
    M = M.subs({e: 0, j: 0, u: eta, f: 0, k: 0})
    N = M[1:, :5]-eta*M[1:, 5]*M[0, :5]
    solved = {d: eta*b*o, i: eta*g*o, m: eta*h*o, p: eta*(i*o+1)}
    assert N[1, :].subs(solved).subs(i, eta*g*o).applyfunc(sp.expand).is_zero_matrix
    N = N.subs(solved).subs(i, eta*g*o)
    assert sp.factor(N[0, 1]+eta*(g+eta)*(b*o-2*eta*h)/2) == 0
    assert sp.factor(N[4, 1]+g*o*(b*o-2*eta*h)/2) == 0
    N = N.subs(h, eta*b*o/2)
    assert sp.expand(2*N[4, 0]+(a*g-b*b)*o**2-4) == 0
    for nonzero_g in (True, False):
        chart = N.subs(a, (b**2+4/o**2)/g) if nonzero_g else N.subs(g, 0)
        chart = chart.subs(c, sp.solve(chart[0, 0], c)[0])
        if nonzero_g:
            assert sp.cancel(chart[0, 2]-eta*chart[2, 1]/g) == 4
        else:
            assert sp.expand(chart[2, 0]+b*(a*o**2-4*l+4*eta*o**2)/4) == 0
            rem = chart[0, 2].subs(l, (a+4*eta)*o**2/4)
            assert sp.expand(rem).subs(b**2, -4/o**2) == 4


def check_group(G, beta):
    A, B, C, D, F, L = sp.symbols("A B C D F L", nonzero=True)
    change = sp.Matrix([[A**2, 2*A*B, 0, 0, 0, 2*A*D+beta*B**2],
                        [0, A*C, 0, 0, 0, A*F+beta*B*C],
                        [0, 0, A*L, B*L, D*L, 0],
                        [0, 0, 0, C*L, F*L, 0],
                        [0, 0, 0, 0, A*L, 0], [0, 0, 0, 0, 0, A**2]])
    moved = change*G*change.T/(A**2*C*L)
    assert sp.cancel(moved[1, 2]-(h+F*o/C+B*(i+beta*o)/A)) == 0
    c_new = A*c/C+B*(e*h/o+2*h)/C+D*(e+2*o)/C+B**2*(beta*o+2*i)/(A*C)
    assert sp.cancel(moved[0, 2]-c_new) == 0
    assert [sp.cancel(moved[v, w]) for v, w in [(1, 3), (0, 4), (2, 5)]] == [C*i/A, A*e/C, A*o/C]


if __name__ == "__main__":
    four_charts()
    print("PASS: four native xp lifts, exceptional pivots, universal relations and flag changes")
