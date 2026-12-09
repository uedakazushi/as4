"""Symbolic boundary maps for the two ordinary CY two-commutator closures.

Source notation is (VR), (VC), (VG), (VM1) and the nonshared Segre theorem.
All computations take place over the rational function field QQ(t).
"""
import sympy as sp


def disjoint_segre():
    # Mixed relations y*x = T(x tensor y), with commuting a,b and c,d.
    s = sp.Symbol("s")
    q = -1 + s**2
    alpha, beta = (q + 1/q)/2, (q - 1/q)/2
    diagonal = sp.diag(1, -1)
    shear = sp.Matrix([[0, 1], [0, 0]])
    product = sp.kronecker_product
    for p, r, special in [
        (diagonal + shear/s, diagonal - 8*s*shear/beta, -sp.eye(4) - 8*product(shear, shear)),
        (diagonal + 8*shear/beta, diagonal, -sp.eye(4) + 8*product(shear, diagonal)),
    ]:
        assert p**2 == r**2 == sp.eye(2)
        crossing = (alpha*sp.eye(4) + beta*product(p, r)).applyfunc(sp.cancel)
        assert crossing.subs(s, 0) == special
    assert (alpha*sp.eye(4) + beta*product(diagonal, diagonal)
            - sp.diag(q, 1/q, 1/q, q)).applyfunc(sp.cancel).is_zero_matrix


def veronese():
    t = sp.Symbol("t")
    beta = 2*t/(3*t+1)
    gamma = beta*(t-1)
    h = t+2*beta-1
    shear = sp.Matrix([[1, 1/h, 1/h**2], [0, 1, 2/h], [0, 0, 1]])
    diagonal = sp.diag((1-t)/2, (1+t-2*beta)/2, beta)
    conjugate = (shear*diagonal*shear.inv()).applyfunc(sp.cancel)
    vector = (shear*sp.Matrix([0, h, 0])).applyfunc(sp.cancel)
    third = sp.Rational(1, 3)
    x = sp.Matrix([0, sp.Rational(3, 4), -sp.Rational(9, 16), 0, third,
                   sp.Rational(1, 2), 0, 0, third, 0, 0])
    # Substitute the published isotropic B_I into the linear change (VG)--(VC).
    special_matrix = sp.Matrix([[(1-x[4])/2, (2*x[1]-x[5])/4, x[2]],
                                [-2*x[7], (x[4]-2*x[8]+1)/2, x[5]],
                                [-x[9], (x[7]-x[10])/2, x[8]]])
    special_vector = sp.Matrix([x[1]+x[5]/2, x[4]+2*x[8]-1, x[7]+x[10]])
    assert conjugate.subs(t, third) == special_matrix
    assert vector.subs(t, third) == special_vector
    assert gamma.subs(t, third) == -sp.Rational(2, 9)
    # At r=(0,rho_t,0), only the coefficients of aC and bD remain in [D,C].
    scale_c = sp.Rational(4, 3)
    scale_d = -4*beta
    scaled_vr = sp.Matrix([-scale_c/(2*t), scale_c/(t-1), scale_d/(2*beta),
                           -scale_d/(2*(2*beta-1)), scale_d/gamma, scale_c/gamma])
    assert scaled_vr.applyfunc(sp.cancel).subs(t, -third) == sp.Matrix([2, -1, -2, 1, 3, 0])


def quantum_twist():
    q, b, c, d = sp.symbols("q b c d", nonzero=True)
    parameters = [q, b, c, d]
    # d_a=1, in order ab,ac,ad,bc,bd,cd.
    coefficients = sp.Matrix([b, q*c, d/q, c/(q*b), q*d/b, d/c])
    assert sp.cancel(coefficients[0]*coefficients[3]/coefficients[1]) == q**-2
    assert sp.cancel(coefficients.jacobian(parameters)[:4, :].det()) != 0


if __name__ == "__main__":
    disjoint_segre()
    veronese()
    quantum_twist()
    print("PASS: both Segre and both Veronese degenerations; four independent quantum twist parameters.")
