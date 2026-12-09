#!/usr/bin/env python3
"""All-coefficient central-binary first-family smoothing into Z_infinity.

Check the central products, algebraic square root, rank-six cyclic Gram,
fixed minor, all 256 original endpoint coefficients, and separation of the
four central axes.  The dense open m*f_plus*f_minus != 0 is smoothed; the
full original source has a regular six-column map with minor -1, so its
remaining endpoints follow by closedness and source irreducibility.

AS regularity of the original endpoints is an independent all-parameter
theorem in SCALAR_MINUS_ZERO_FOUR_CENTRAL_BINARY.tex.  The deformed candidates
are placed in Z_infinity using the separate transverse-image theorem, not
by treating finite Gram ranks as an AS sufficiency test.

Only Python 3 and SymPy are required.  No external or fixed certificate is
read, generated, or overwritten.  Shared cyclic-Gram helpers are imported
from verify_moduli_tangent_binary_smoothing.py.
"""
from itertools import combinations, product
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from moduli_tangent import build_tangent_data
from verify_moduli_tangent_binary_smoothing import J, adjacent, quartic, zero


s, m, S, lam, fp, fm = sp.symbols("s m S lambda f_plus f_minus")
delta = fp * fm
curve = S**4 - 4*(m**2 + s**2*delta)*S**2 + 16*s**2*delta
COLUMNS = (1, 11, 2, 3, 6, 7)  # ab, cd, ac, ad, bc, bd


def zero_on_curve(matrix):
    """Reduce lambda^2=m^2-1, then the monic equation for S."""
    lambda_field = sp.QQ.frac_field(s, m, S, fp, fm)
    lambda_equation = sp.Poly(lam**2-m**2+1, lam, domain=lambda_field)
    S_field = sp.QQ.frac_field(s, m, lam, fp, fm)
    S_equation = sp.Poly(curve, S, domain=S_field)
    for entry in matrix:
        numerator = sp.fraction(sp.cancel(entry))[0]
        remainder = sp.Poly(numerator, lam, domain=lambda_field).rem(
            lambda_equation).as_expr()
        numerator = sp.fraction(sp.cancel(remainder))[0]
        assert sp.Poly(numerator, S, domain=S_field).rem(S_equation).is_zero


def original_endpoint():
    """Original central-binary quartic, independently of deformed products."""
    Q = sp.Matrix([[0, 1], [1, 0]])
    F = sp.diag(fp, fm)
    K = m*sp.kronecker_product(Q, Q) + lam*J
    coefficients = {}

    def put(word, value):
        for _ in range(4):
            if word in coefficients:
                assert sp.cancel(coefficients[word]-value) == 0
            coefficients[word] = value
            word = word[-1:]+word[:-1]

    for i, j, a, b in product(range(2), repeat=4):
        put((i, j, 2+a, 2+b), Q[i, j]*Q[a, b])
        put((i, 2+a, j, 2+b), K[2*i+a, 2*j+b])
        put((2+i, 2+j, 2+a, 2+b), Q[i, j]*F[a, b]+F[i, j]*Q[a, b])
    return sp.Matrix(16, 16, lambda i, j: coefficients.get(
        (i//4, i % 4, j//4, j % 4), 0))


def check_smoothing():
    p, q = sp.Matrix([1, 0]), sp.Matrix([0, 1])
    g = sp.Matrix([[0, 1], [1, 0]])
    multiplication = {(0, 0): s*q, (0, 1): p, (1, 0): p, (1, 1): s*q,
                      (2, 2): fp*p, (2, 3): q, (3, 2): q, (3, 3): fm*p}
    C = adjacent(multiplication, g)
    expected_C = sp.Matrix([[s*fp, 0, 0, 1], [0, s*fm, 1, 0],
                            [0, 1, s*fp, 0], [1, 0, 0, s*fm]])
    zero(C-expected_C)
    zero(sp.Matrix([C.det()-(1-s**2*delta)**2]))
    N = J*C
    B = N**2-(1+s**2*delta)*sp.eye(4)
    zero(B**2-4*s**2*delta*sp.eye(4))
    expected_CB = sp.Matrix([
        [2*s*fp, 0, 0, 2*s**2*delta],
        [0, 2*s*fm, 2*s**2*delta, 0],
        [0, 2*s**2*delta, 2*s*fp, 0],
        [2*s**2*delta, 0, 0, 2*s*fm]])
    zero(C*B-expected_CB)
    alpha = (S-4*s**2*delta/S)/(2*(1-s**2*delta))
    beta = (4/S-S)/(4*(1-s**2*delta))
    L = N*(alpha*sp.eye(4)+beta*B)
    H = J*L
    partial_transpose = sp.Matrix(4, 4, lambda a, b: H[
        2*(a//2)+b % 2, 2*(b//2)+a % 2])
    zero(H-partial_transpose)
    zero(L*N-N*L)
    zero_on_curve(L**2-N**2-lam**2*sp.eye(4))
    zero(L.subs({s: 0, S: 2*m})-m*sp.diag(1, -1, -1, 1))
    K = H+lam*J
    zero_on_curve(sp.Matrix([K.det(method="domain-ge")-(1-s**2*delta)**2]))
    mixed = sp.Matrix.vstack(K.row_join(C), C.row_join(H-lam*J))
    coefficients = sp.eye(4).row_join((L-lam*sp.eye(4))*N.inv())
    zero_on_curve(mixed-mixed[:, :4]*coefficients)
    gram = quartic(multiplication, g, C, K)
    for a, b, c, d in product(range(4), repeat=4):
        zero(sp.Matrix([gram[4*a+b, 4*c+d]-gram[4*d+a, 4*b+c]]))
    corner = gram.extract(COLUMNS, COLUMNS)
    zero(corner[:2, :2]-sp.Matrix([[0, 1], [1, 0]]))
    zero(corner[:2, 2:])
    zero(corner[2:, :2])
    zero(corner[2:, 2:]-K)
    zero_on_curve(sp.Matrix([corner.det(method="domain-ge")+(1-s**2*delta)**2]))
    odd = sp.Matrix(4, 4, lambda a, b: sum(
        sp.LeviCivita(a, i, j, k)*gram[4*b+i, 4*j+k]
        for i, j, k in product(range(4), repeat=3))/6)
    zero(odd-sp.Rational(1, 3)*lam*sp.diag(-1, -1, 1, 1))
    endpoint = original_endpoint()
    zero(gram.subs({s: 0, S: 2*m})-endpoint)
    # This identity holds on the entire original source, including m=0 or F=0.
    endpoint_minor = endpoint.extract(COLUMNS, COLUMNS).det(method="domain-ge")
    assert sp.cancel(endpoint_minor+(m**2-lam**2)**2) == 0
    print("PASS: central products, B^2, square-root/Schur identities, cyclicity, "
          "fixed six-minor -(1-s^2*delta)^2, odd operator, and 256 endpoint coefficients")
    return endpoint


def check_branch_and_axes():
    zero(sp.Matrix([sp.diff(curve, S).subs({s: 0, S: 2*m})-16*m**3]))
    h = sp.symbols("h")
    for sign in (-1, 1):
        root = (S+sign*4*s*h/S)/2
        numerator = sp.fraction(sp.cancel(root**2-m**2-s**2*h**2-sign*2*s*h))[0]
        equation = curve.subs(delta, h**2)
        assert sp.Poly(numerator, S, domain=sp.QQ.frac_field(s, m, h)).rem(
            sp.Poly(equation, S, domain=sp.QQ.frac_field(s, m, h))).is_zero
    axes = [sp.Matrix([1, s]), sp.Matrix([1, -s]),
            sp.Matrix([h, 1]), sp.Matrix([h, -1])]
    axis_product = sp.prod(sp.Matrix.hstack(a, b).det()
                           for a, b in combinations(axes, 2))
    zero(sp.Matrix([axis_product-4*s*h*(1-s**2*h**2)**2]))
    print("PASS: etale endpoint branch; four central axes distinct on s*h*(1-s^2*h^2)!=0")


def check_image_point(endpoint):
    x = sp.symbols("x", nonzero=True)
    relation = endpoint[:, COLUMNS].subs({m: (x+1/x)/2, lam: (x-1/x)/2})
    point = {x: 2, fp: 2, fm: 3}
    data = build_tangent_data(relation.subs(point),
                             [relation.diff(z).subs(point) for z in (x, fp, fm)])
    rank = lambda M: len(DomainMatrix.from_Matrix(M).convert_to(sp.QQ).rref()[1])
    ranks = [rank(data[name]) for name in ("mu", "theta", "orbit", "parameters")]
    ranks.append(rank(data["orbit"].row_join(data["parameters"])))
    assert ranks == [44, 41, 14, 3, 15], ranks
    print("PASS QQ point: mu44, theta41, orbit14, parameters3, saturated15")


def main():
    check_branch_and_axes()
    endpoint = check_smoothing()
    check_image_point(endpoint)
    print("PASS: central-binary first-family full-source containment checks")


if __name__ == "__main__":
    main()
