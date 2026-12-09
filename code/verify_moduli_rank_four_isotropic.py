#!/usr/bin/env python3
"""Exact identities for the rank-C=2, rank-D=4 isotropic smoothing.

The proof of coverage and the square obstruction is in rank_four_isotropic.tex.
This checker verifies the full symbolic Gram and curvature identities.  It does
not infer AS regularity or finiteness of a quadratic dual from finite ranks.
"""

from itertools import product

import sympy as s


def zero(value):
    reduced = s.factor(s.cancel(value))
    assert reduced == 0, reduced


def equal(left, right):
    assert left.shape == right.shape
    for x, y in zip(left, right):
        zero(x - y)


alpha, beta, eps, r, lam, d, u = s.symbols(
    "alpha beta eps r lam d u", nonzero=True
)
# This rational chart imposes lambda^2 = r^2 det(M)/alpha identically.
gamma = beta**2 / alpha + lam**2 / r**2
M = s.Matrix([[alpha, beta, 0], [beta, gamma, 0], [0, 0, 0]])
N = s.Matrix([[beta, gamma, 0], [gamma, eps, 0], [0, 0, 0]])
delta = s.factor(M[:2, :2].det())
delta1 = s.factor(N[:2, :2].det())
eta = alpha - d * delta * u + delta1 * u**2
t = lam**2 * u / eta
C = (d * delta - u * delta1) / alpha
c = lam**2 / r
P = s.Matrix([[0, 0, r], [0, C, beta * r / alpha], [r, beta * r / alpha, t]])


def pairing(i, j, k, l):
    return (
        M[i, j] * P[k, l]
        + P[i, j] * M[k, l]
        - d * M[i, j] * M[k, l]
        + u * N[i, j] * N[k, l]
    )


cyclic_pairs = [(1, 2), (2, 0), (0, 1)]
curvature = s.Matrix(
    [
        [pairing(i, l, j, k) - pairing(i, k, j, l) for k, l in cyclic_pairs]
        for i, j in cyclic_pairs
    ]
)
K = s.Matrix([[-gamma * t, beta * t, c], [beta * t, -alpha * t, 0], [c, 0, 0]])
equal(curvature, K)
equal(K * P[:, 2], s.Matrix([0, 0, lam**2]))
zero(K.det() - alpha * t * c**2)
zero(u * (lam**2 + alpha * t * C) - alpha * t)
print("PASS: all six curvature entries and the missing-line identity")

G = s.Matrix(
    [
        [0, 0, lam, 0, 0, 1],
        [0, C, 0, lam, 0, 0],
        [lam, 0, -gamma * t, beta * t, c, 0],
        [0, lam, beta * t, -alpha * t, 0, 0],
        [0, 0, c, 0, 0, 0],
        [1, 0, 0, 0, 0, d],
    ]
)
zero(G.det() + c**2 * lam**2 * alpha / eta)

# Columns dual to U0, U1, and p.  No inverse with artificial poles is used.
w0 = s.Matrix([-d, 0, 0, 0, lam * d / c, 1])
w1 = s.Matrix([0, u, 0, eta / (alpha * lam), -beta * lam * u / (alpha * c), 0])
q = s.Matrix([1, 0, 0, 0, -lam / c, 0])
W = w0.row_join(w1).row_join(q)
selector = s.eye(6)[:, [0, 1, 5]]
equal(G * W, selector)
B = s.Matrix([[-d, 0, 1], [0, u, 0], [1, 0, 0]])
equal(W.T * G * W, B)
print("PASS: determinant and exact inverse Gram submatrix")

for i, j, k, l in product(range(3), repeat=4):
    left = s.Matrix([M[i, j], N[i, j], P[i, j]])
    right = s.Matrix([M[k, l], N[k, l], P[k, l]])
    zero((left.T * B * right)[0] - pairing(i, j, k, l))
print("PASS: all 81 horizontal symmetric pairings")

# Verify all ordered two-letter pairings by the same six-dimensional Gram.
def cubic(i, j, k):
    if 2 in (i, j, k):
        return s.Integer(0)
    ones = i + j + k
    return [alpha, beta, gamma, eps][ones]


def sign3(indices):
    if len(set(indices)) != 3:
        return 0
    inversions = sum(indices[i] > indices[j] for i in range(3) for j in range(i + 1, 3))
    return (-1) ** inversions


g = s.Matrix([1, 0, 0])


def top(word):
    """Letters are 0=z, 1=e0, 2=e1, 3=e2."""
    nz = word.count(0)
    hword = tuple(a - 1 for a in word if a)
    if nz == 4:
        return d
    if nz == 3:
        return g[hword[0]]
    if nz == 2:
        return P[hword[0], hword[1]]
    if nz == 1:
        zpos = word.index(0)
        rotated = word[zpos + 1 :] + word[:zpos]
        xyz = tuple(a - 1 for a in rotated)
        return cubic(*xyz) + lam * sign3(xyz)
    i, j, k, l = hword
    return pairing(i, j, k, l) + pairing(i, l, j, k) - pairing(i, k, j, l)


unit = [s.eye(6)[:, i] for i in range(6)]
U = [unit[0], unit[1], (r * unit[2] + beta * r / alpha * unit[3] + t * unit[4]) / lam]


def two_letter(i, j):
    if i == j == 0:
        return unit[5]
    if i == 0 or j == 0:
        return U[(j if i == 0 else i) - 1]
    a, b = i - 1, j - 1
    sym = W * s.Matrix([M[a, b], N[a, b], P[a, b]])
    if a == b:
        return sym
    missing = 3 - a - b
    return sym + sign3((a, b, missing)) * unit[2 + missing]


words = list(product(range(4), repeat=2))
vectors = {w: two_letter(*w) for w in words}
for w in product(range(4), repeat=4):
    zero((vectors[w[:2]].T * G * vectors[w[2:]])[0] - top(w))
print("PASS: all 256 ordered top coefficients match the six-dimensional Gram")

P0 = s.Matrix([[0, 0, r], [0, d * delta / alpha, beta * r / alpha], [r, beta * r / alpha, 0]])
equal(P.subs(u, 0), P0)
equal(K.subs(u, 0), s.Matrix([[0, 0, c], [0, 0, 0], [c, 0, 0]]))
zero(eta.subs(u, 0) - alpha)
zero(s.diff(t, u).subs(u, 0) - lam**2 / alpha)
print("PASS: regular endpoint and nonzero first derivative of P(s,s)")

# c(R)=0 and contraction ranks are open hypotheses in the proof.  One exact
# rational instance checks that the explicit formulas also meet them.
sample = {alpha: 1, beta: 1, eps: 3, r: 1, lam: 1, d: 2}
for parameter in [0, s.Rational(1, 7)]:
    values = dict(sample)
    values[u] = parameter
    mat = s.Matrix([[top(w + v).subs(values) for v in words] for w in words])
    symcols = []
    for i in range(4):
        for j in range(i, 4):
            col = mat[:, words.index((i, j))]
            if i != j:
                col = (col + mat[:, words.index((j, i))]) / 2
            symcols.append(col)
    assert mat.rank() == 6
    assert s.Matrix.hstack(*symcols).rank() == 6
    assert s.Matrix([[top((i,) + v).subs(values) for v in product(range(4), repeat=3)] for i in range(4)]).rank() == 4
print("PASS: exact endpoint and general-point samples have ranks (4,6,4) and c(R)=0")
