#!/usr/bin/env python3
"""All-coefficient smoothing of the two tangent-binary families.

Checks the two explicit central-product deformations, the algebraic square
root on S^4-4(r^2+s^2)S^2+16s^2=0, the full cyclic quartic, rank-six Gram
factorization, all 256 endpoint coefficients, and generic separation of
the four central axes.  The endpoint AS theorem is the independent input
SCALAR_MINUS_ZERO_FOUR_TANGENT_BINARY.tex.  The deformed candidate points
need not be asserted AS: their containment in Z_infinity follows from the
separate transverse-source closure theorem and specialization.

Only Python 3 and SymPy are required.  No fixed or external certificate is
read, created, or overwritten; all identities are regenerated symbolically.
"""
from itertools import product, combinations
import sympy as sp


s, r, S, lam = sp.symbols("s r S lambda")
epsilon = sp.Matrix([[0, 1], [-1, 0]])
J = sp.kronecker_product(epsilon, epsilon)
F = S**4-4*(r**2+s**2)*S**2+16*s**2
COLUMNS = (1, 5, 2, 3, 6, 7)  # ab, bb, ac, ad, bc, bd


def zero(matrix):
    assert all(sp.cancel(entry) == 0 for entry in matrix)


def zero_on_curve(matrix):
    """Reduce lambda^2=r^2-1, followed by the monic equation for S."""
    lambda_field = sp.QQ.frac_field(s, r, S)
    lambda_equation = sp.Poly(lam**2-r**2+1, lam, domain=lambda_field)
    S_field = sp.QQ.frac_field(s, r, lam)
    S_equation = sp.Poly(F, S, domain=S_field)
    for entry in matrix:
        numerator = sp.fraction(sp.cancel(entry))[0]
        remainder = sp.Poly(numerator, lam, domain=lambda_field).rem(
            lambda_equation).as_expr()
        numerator = sp.fraction(sp.cancel(remainder))[0]
        assert sp.Poly(numerator, S, domain=S_field).rem(S_equation).is_zero


def central_products(kind, parameter):
    p, q = sp.Matrix([1, 0]), sp.Matrix([0, 1])
    if kind == "ts":
        g = sp.diag(1, -1)
        aa, ab, bb = parameter**2*(p-q), p+q, p-q
        cc, cd, dd = p, sp.zeros(2, 1), q
    else:
        g = sp.Matrix([[0, 1], [1, 0]])
        aa, ab, bb = parameter*q, p, q
        cc, cd, dd = parameter*p, q, p
    multiplication = {
        (0, 0): aa, (0, 1): ab, (1, 0): ab, (1, 1): bb,
        (2, 2): cc, (2, 3): cd, (3, 2): cd, (3, 3): dd,
    }
    return multiplication, g


def adjacent(multiplication, g):
    return sp.Matrix(4, 4, lambda a, b: (
        multiplication[a//2, b//2].T*g
        *multiplication[2+a % 2, 2+b % 2])[0])


def quartic(multiplication, g, C, K):
    coefficients = {}

    def put(word, value):
        for _ in range(4):
            if word in coefficients:
                assert sp.cancel(coefficients[word]-value) == 0
            coefficients[word] = value
            word = word[-1:]+word[:-1]

    for offset in (0, 2):
        for a, b, c, d in product(range(offset, offset+2), repeat=4):
            put((a, b, c, d), (multiplication[a, b].T*g*multiplication[c, d])[0])
    for i, k, j, ell in product(range(2), repeat=4):
        put((i, k, j+2, ell+2), C[2*i+j, 2*k+ell])
        put((i, j+2, k, ell+2), K[2*i+j, 2*k+ell])
    return sp.Matrix(16, 16, lambda a, b: coefficients.get(
        (a//4, a % 4, b//4, b % 4), 0))


def check_family(kind):
    multiplication, g = central_products(kind, s)
    C = adjacent(multiplication, g)
    if kind == "ts":
        expected_C = sp.Matrix([[s**2, 0, 1, 0], [0, s**2, 0, -1],
                                [1, 0, 1, 0], [0, -1, 0, 1]])
        expected_H0 = sp.Matrix([[0, 0, -r, 0], [0, 0, 0, r],
                                 [-r, 0, -1/r, 0], [0, r, 0, -1/r]])
        sign, internal_det = -1, -4
    else:
        expected_C = sp.Matrix([[s**2, 0, 0, 1], [0, s, 1, 0],
                                [0, 1, s, 0], [1, 0, 0, 1]])
        expected_H0 = sp.Matrix([[0, 0, 0, r], [0, 0, r, 0],
                                 [0, r, 0, 0], [r, 0, 0, 1/r]])
        sign, internal_det = 1, -1
    zero(C-expected_C)
    assert sp.factor(C.det()) == (s-1)**2*(s+1)**2
    N = J*C
    D = N**2-(1+s**2)*sp.eye(4)
    zero(D**2-4*s**2*sp.eye(4))
    f = (S-4*s**2/S)/(2*(1-s**2))
    b = (4/S-S)/(4*(1-s**2))
    L = sign*N*(f*sp.eye(4)+b*D)
    H = J*L
    partial_transpose = sp.Matrix(4, 4, lambda a, b: H[
        2*(a//2)+b % 2, 2*(b//2)+a % 2])
    zero(H-partial_transpose)
    zero(L*N-N*L)
    zero_on_curve(L**2-N**2-lam**2*sp.eye(4))
    zero(H.subs({s: 0, S: 2*r})-expected_H0)
    K = H+lam*J
    zero_on_curve(sp.Matrix([K.det(method="domain-ge")-(1-s**2)**2]))
    # Rank-four factorization of the entire eight-by-eight mixed block.
    mixed = sp.Matrix.vstack(sp.Matrix.hstack(K, C),
                             sp.Matrix.hstack(C, H-lam*J))
    coefficients = sp.eye(4).row_join((L-lam*sp.eye(4))*N.inv())
    zero_on_curve(mixed-mixed[:, :4]*coefficients)
    gram = quartic(multiplication, g, C, K)
    for a, b, c, d in product(range(4), repeat=4):
        assert sp.cancel(gram[4*a+b, 4*c+d]-gram[4*d+a, 4*b+c]) == 0
    # This fixed six-column map remains independent at every allowed endpoint.
    corner = gram.extract(COLUMNS, COLUMNS)
    zero(corner[:2, 2:])
    zero(corner[2:, :2])
    assert corner[:2, :2].det() == internal_det
    zero(corner[2:, 2:]-K)
    zero_on_curve(sp.Matrix([corner.det(method="domain-ge")
                            -internal_det*(1-s**2)**2]))
    odd = sp.Matrix(4, 4, lambda a, b: sum(
        sp.LeviCivita(a, i, j, k)*gram[4*b+i, 4*j+k]
        for i, j, k in product(range(4), repeat=3))/6)
    zero(odd-sp.Rational(1, 3)*lam*sp.diag(-1, -1, 1, 1))
    endpoint_products, endpoint_g = central_products(kind, sp.Integer(0))
    endpoint_C = adjacent(endpoint_products, endpoint_g)
    original = quartic(endpoint_products, endpoint_g, endpoint_C,
                       expected_H0+lam*J)
    zero(gram.subs({s: 0, S: 2*r})-original)
    print(f"PASS {kind}: central products, D^2, partial transpose, "
          f"square-root/Schur identities, fixed six-minor "
          f"{internal_det}*(1-s^2)^2, cyclicity, and all 256 endpoint coefficients")


def axes_and_branch_checks():
    assert sp.factor(sp.diff(F, S).subs({s: 0, S: 2*r})) == 16*r**3
    for sign in (-1, 1):
        root = (S+sign*4*s/S)/2
        zero_on_curve(sp.Matrix([root**2-r**2-sign*2*s-s**2]))
    ts = [sp.Matrix([s+1, 1-s]), sp.Matrix([s-1, -s-1]),
          sp.Matrix([1, 0]), sp.Matrix([0, 1])]
    h = sp.symbols("h")
    tt = [sp.Matrix([1, h]), sp.Matrix([-1, h]),
          sp.Matrix([h, 1]), sp.Matrix([h, -1])]
    products = []
    for lines in (ts, tt):
        products.append(sp.factor(sp.prod(sp.Matrix.hstack(a, b).det()
                                         for a, b in combinations(lines, 2))))
    assert sp.cancel(products[0]+4*s*(s**2-1)**2) == 0
    assert sp.cancel(products[1]+4*h**2*(h**4-1)**2) == 0
    print("PASS: etale endpoint branch and four distinct central axes "
          "on s*(s^2-1)!=0 (with h^2=s for tt)")


def main():
    axes_and_branch_checks()
    for kind in ("ts", "tt"):
        check_family(kind)
    print("PASS: all-coefficient tangent-binary smoothing; closure "
          "containment uses the separate transverse-image theorem")


if __name__ == "__main__":
    main()
