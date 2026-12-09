"""Exact construction and closed rank checks for the single zero mixed product."""
from itertools import product

import sympy as sp


def binary_moments(word, x, central, other, slope, moments, theta):
    # Substitute the other letter by e + slope * central.  Here xe=-ex
    # and words containing all three letters x, e and central vanish.
    value = 0
    positions = [i for i, w in enumerate(word) if w == other]
    for flags in product((0, 1), repeat=len(positions)):
        letters = list(word)
        for i, flag in zip(positions, flags):
            letters[i] = central if flag else "e"
        num_x, num_e = letters.count(x), letters.count("e")
        if num_e == 0:
            value += slope**sum(flags)*moments[num_x-1]
        elif num_e == num_x == 2:
            inversions = sum(letters[i] == "e" and letters[j] == x
                             for i in range(4) for j in range(i+1, 4))
            value += (-1)**inversions*theta
    return value


def top(word, s, t, aa, cc, theta, phi, ff):
    if "a" in word:
        return (0 if "c" in word else
                binary_moments(word, "a", "d", "b", s, aa, theta))
    if "c" in word:
        return binary_moments(word, "c", "b", "d", t, cc, phi)
    return ff[word.count("d")]


def gram(s, t, aa, cc, theta, phi, ff):
    j = sp.Matrix([[aa[3], aa[2]], [aa[2], aa[1]]])
    k = sp.Matrix([[cc[3], cc[2]], [cc[2], cc[1]]])
    q, r, v = sp.Matrix([aa[1], aa[0]]), sp.Matrix([cc[1], cc[0]]), sp.Matrix([1, 0])
    ha = sp.Matrix.hstack(s*s*q+theta*v, s*q, q)
    hc = sp.Matrix.hstack(r, t*r, t*t*r+phi*v)
    big = sp.diag(j, k)
    h = ha.col_join(hc)
    bottom = sp.Matrix(3, 3, lambda i, j: ff[i+j])
    return big.row_join(h).col_join(h.T.row_join(bottom))


def main():
    s, t, theta, phi = sp.symbols("s t theta phi")
    aa, cc, ff = sp.symbols("a1:5"), sp.symbols("c1:5"), sp.symbols("f0:5")
    args = (s, t, aa, cc, theta, phi, ff)
    words = tuple(product("abcd", repeat=4))
    omega = {w: top(w, *args) for w in words}
    assert all(omega[w] == omega[w[::-1]] == omega[w[1:] + w[:1]] for w in words)
    sym = ("aa", "ad", "cc", "bc", "bb", "bd", "dd")
    mi = gram(*args)
    assert (sp.Matrix(7, 7, lambda i, j: omega[tuple(sym[i]+sym[j])])-mi).is_zero_matrix
    xx = {tuple(w): sp.eye(9)[:, i] for i, w in enumerate(sym)}
    xx.update({w[::-1]: v for w, v in xx.items()})
    xx["a", "c"] = xx["c", "a"] = sp.zeros(9, 1)
    eye = sp.eye(9)
    for x, y, sympart, skew in (("a", "b", s*xx["a", "d"], 7),
                                ("c", "d", t*xx["b", "c"], 8)):
        xx[x, y] = sympart + eye[:, skew]
        xx[y, x] = sympart - eye[:, skew]
    joint = sp.diag(mi, -theta, -phi)
    for w in words:
        assert (omega[w] - (xx[w[:2]].T*joint*xx[w[2:]])[0]).expand() == 0

    data = (1, 1, (1, 1, 0, 1), (1, 1, 0, 1), 1, -1, (7, 5, 4, 3, 3))
    sub = dict(zip((s, t, *aa, *cc, theta, phi, *ff),
                   (1, 1, *data[2], *data[3], 1, -1, *data[-1])))
    m = gram(*data)
    assert m.rank() == 4 and m[:, [1, 3, 5]].rank() == 3
    assert m[:, [0, 1, 3, 4, 5]].rank() == 4
    pair = joint.subs(sub)
    annihilator = pair[:, [0, 1, 7]]
    quotient = sp.Matrix.hstack(*annihilator.T.nullspace()).T*pair
    bprod = sp.Matrix.hstack(*(quotient*xx["b", j].subs(sub) for j in "bcd"))
    e, = bprod.nullspace()
    eprod = sp.Matrix.hstack(*(quotient*sum((u*xx[x, j].subs(sub)
                               for u, x in zip(e, "bcd")), sp.zeros(9, 1))
                               for j in "bcd"))
    assert bprod.rank() == eprod.rank() == 2
    print("PASS: 256 cyclic reversed quartic entries, full symbolic middle Gram, regular rational point")


if __name__ == "__main__":
    main()
