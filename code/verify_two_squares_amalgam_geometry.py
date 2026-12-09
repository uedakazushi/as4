#!/usr/bin/env python3
"""Exact geometry of mutual-zero pairs on the finite two-square chart.

No external certificates are read or overwritten.  This checks the stated
finite symbolic identities; the exhaustion of all pairs is proved in prose,
and AS regularity remains the input of the existing thirteen-ideal proof.
Run: python3 verify_two_squares_amalgam_geometry.py
Dependencies: Python 3, SymPy (python-flint is optional).
"""
import sympy as sy
from sympy.polys.matrices import DomainMatrix

p, t, s = sy.symbols("p t s")
Rational = sy.Rational


def word(i, j):
    v = sy.zeros(16, 1)
    v[4 * i + j] = 1
    return v


def wedge(i, j):
    return word(i, j) - word(j, i)


def sym(i, j):
    return (word(i, j) + word(j, i)) / 2


Kab, Kac, Kad, Kbc, Kbd, Kcd = (
    wedge(i, j) for i in range(4) for j in range(i + 1, 4)
)
Q = -Kac + t * Kad - t * Kbc + t**2 * Kbd
R = sy.Matrix.hstack(
    sym(0, 2) + p * t * Q / 4 + t * Kbd / 2,
    sym(0, 3) + p * Q / 4 - (Kac + Kcd) / 2,
    sym(1, 2) - p * Q / 4 + (Kab + Kac) / 2,
    sym(1, 3) - p * Q / (4 * t) + Kac / (2 * t),
    Kab + Kac + Kbd + Kcd,
    word(0, 0) + word(2, 2) + p * Q / 2 - Kac,
)


def is_zero(expr):
    return sy.cancel(expr) == 0


def check_zero(matrix):
    assert all(is_zero(q) for q in matrix)


def recover_original_relations():
    """Rebuild the existing Schur formula, then apply a0=a,b0=8b,c0=c,d0=8d.

    Source definitions: verify_cy_one_commutator_segre_two_squares_external.py
    and verify_cy_one_commutator_two_squares_cross_open.py.
    """
    v = t / 8
    aa, bb, cc, dd, ee = (p + 2) / v, p + 2, -p * v, -p * v**2, v / 32 + p * v**3
    x = [aa, -bb, -cc, bb, -cc, cc, -dd, dd, ee, 1, 8, 0, 0, Rational(1, 8), 1]
    a0 = sy.zeros(4)
    a0[0, 3] = a0[3, 0] = Rational(1, 2)
    a0[1, 2] = a0[2, 1] = -Rational(1, 2)
    j0 = sy.zeros(6)
    for i, j, q in [(0, 5, 1), (1, 4, -1), (2, 3, 1)]:
        j0[i, j] = j0[j, i] = q
    c0 = sy.zeros(6)
    c0[1, 4] = c0[4, 1] = Rational(1, 8)
    c0[2, 3] = c0[3, 2] = -Rational(1, 8)
    b0 = sy.Matrix([
        [-2*x[12], x[0], x[1]+2*x[14], x[3]-2*x[9], x[5], 2*x[11]],
        [-2*x[13], x[1], x[2], x[5], x[6], 0],
        [0, x[3], x[5], x[4], x[7], 2*x[13]],
        [0, x[5], x[6], x[7], x[8], 0], x[9:15],
    ])
    d0 = c0 + j0 / 8 - b0[:4, :].T * a0.inv() * b0[:4, :]
    km = sy.Matrix.hstack(Kab, Kac, Kad, Kbc, Kbd, Kcd)
    u0 = sy.Matrix.hstack(sym(0, 2), sym(0, 3), sym(1, 2), sym(1, 3), word(0, 0)+word(2, 2))
    raw = sy.Matrix.hstack(u0[:, :4]+km*b0[:4, :].T*a0.inv(), km*b0[4, :].T, u0[:, 4]+km*d0[:, 0])
    scale = sy.diag(1, 8, 1, 8)
    columns = sy.diag(1, Rational(1, 8), Rational(1, 8), Rational(1, 64), Rational(1, 8), 1)
    check_zero(sy.kronecker_product(scale, scale) * raw * columns - R)


def main():
    recover_original_relations()
    P = p * t * (s**2 + 1) + (p * (t**2 + 1) + 2) * s
    fm, fp = p * (t - 1)**2 + 2, p * (t + 1)**2 + 2
    alpha = sy.Matrix([1, s, 1, -1 / s])
    beta = sy.Matrix([1, s, -1, 1 / s])
    values = P * sy.Matrix([[t/(2*s), 1/(2*s), -1/(2*s), -1/(2*s*t), 0, 1/s]])
    check_zero(sy.kronecker_product(alpha, beta).T * R - values)
    check_zero(sy.kronecker_product(beta, alpha).T * R + values)
    assert is_zero(sy.discriminant(P, s) - fm * fp)
    assert is_zero(P.subs(s, 1) - fp) and is_zero(P.subs(s, -1) + fm)
    den = (s + t) * (s * t + 1)
    pval = -2 * s / den
    assert is_zero(P.subs(p, pval))
    assert is_zero(fm.subs(p, pval) - 2*t*(s+1)**2/den)
    assert is_zero(fp.subs(p, pval) - 2*t*(s-1)**2/den)
    G = sy.Matrix([[-s, 0, 1, 1], [1, 0, 0, 0], [0, 1/s, 1, -1], [0, 1, 0, 0]])
    assert G.det() == 2
    rr = (sy.kronecker_product(G.inv(), G.inv()) * R).subs(p, pval).applyfunc(sy.cancel)
    cL = sy.Matrix([-1, -s, 1/s, 1, Rational(1, 2), 0])
    cM = sy.Matrix([1, s, -1/s, -1, Rational(1, 2), 0])
    qL = word(0, 1) - (s+1)/(2*s)*(word(0, 2)+s*word(1, 2)-word(2, 0)-s*word(2, 1))
    qM = -word(1, 0) - (s-1)/(2*s)*(word(0, 3)+s*word(1, 3)-word(3, 0)-s*word(3, 1))
    check_zero(rr * cL - qL)
    check_zero(rr * cM - qM)
    field = sy.QQ.frac_field(s, t)
    dm = DomainMatrix.from_Matrix(rr).convert_to(field)
    cases = [
        ("L", [3, 7, 12, 13, 15], [0, 1, 2, 3, 5], t**2*(s-1)**3*(s+1)/(128*s*den)),
        ("M", [2, 6, 8, 9, 10], [0, 1, 2, 3, 5], t**2*(s-1)*(s+1)**3/(128*s*den)),
        ("S", [2, 3, 6, 7, 8, 9], list(range(6)), t**2*(s-1)**2*(s+1)**2/(64*s*den)),
    ]
    for name, rows, cols, expected in cases:
        actual = field.to_sympy(dm.extract(rows, cols).det())
        assert is_zero(actual - expected), name
        print(f"{name}: determinant = {sy.factor(actual)}")
    # These symbolic nonzero minors and the displayed kernels certify ranks
    # 5,5,6 throughout t*s*(s-1)*(s+1)*(s+t)*(s*t+1) != 0.
    print("PASS: original six relations; all candidate products; discriminant; uniform ranks 5,5,6.")
    print("Consequences with the proved exhaustion: rL=rM=1, rS=0, four degree-two gluing classes.")
    print("Scope: symbolic quadratic identities only; existing AS regularity is not reverified.")


if __name__ == "__main__":
    main()
