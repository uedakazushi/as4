"""Finite order-three markings on the four-simple-base-point CY projection."""

import sympy as sp

from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup


def main():
    lam, x, gamma, sym, alt, aa, bb, cc, volume, _, rel = setup()
    z = sp.Symbol("z")
    cyclo = z**2 + z + 1

    def reduce_coefficient(expr):
        num, den = sp.fraction(sp.cancel(expr))
        return sp.rem(num * sp.invert(den, cyclo, z), cyclo, z).expand()

    def reduce_matrix(matrix):
        return matrix.applyfunc(reduce_coefficient)

    mark = sp.eye(4)[:, [1, 2, 0, 3]] * sp.diag(1, 1, 1, z)
    tensor_mark = sp.kronecker_product(mark, mark)
    ss = (sym.T * sym).inv() * sym.T * tensor_mark * sym
    kk = (alt.T * alt).inv() * alt.T * tensor_mark * alt
    # The symmetric equations are linear in lambda. The other fixed-axis
    # eigenvalue is obtained by conjugating Q(z). Also check fixed-axis value 1.
    for value, normal_lam in [(z, z**2), (sp.Integer(1), None)]:
        move = ss.subs(z, value)
        equations = list(reduce_matrix(move * aa * move.T - aa))
        ideal = sp.groebner(equations + [cyclo], lam, z, domain=sp.QQ)
        expected = [1] if normal_lam is None else [lam - normal_lam, cyclo]
        assert ideal == sp.groebner(expected, lam, z, domain=sp.QQ)

    lam_value = z**2
    aa = aa.subs(lam, lam_value)
    cc = cc.subs(lam, lam_value)
    gamma_value = -(2*z + 1)/24
    skew_equations = list(reduce_matrix(kk*(cc+gamma*volume)*kk.T - cc-gamma*volume))
    assert sp.groebner(skew_equations + [cyclo], gamma, z, domain=sp.QQ) == sp.groebner(
        [gamma-gamma_value, cyclo], gamma, z, domain=sp.QQ
    )

    a, b, c, d, e, f, h = [x[i] for i in (7, 9, 15, 16, 18, 19, 20)]
    xs = (b, -a, -b, -z*d, -z*e, -(z+1)*h, a, a, (z+2)*c/3, b,
          -(z+1)*e, (z+1)*c, z*f, (z+1)*d, z*h, c, d, -(z+1)*f, e, f, h)
    linear = reduce_matrix(ss * bb * kk.T - bb)
    sub = dict(zip(x, xs))
    assert reduce_matrix(linear.xreplace(sub)) == sp.zeros(6)
    # g cyclically permutes the three pairs not containing d and the three
    # containing d. Check the exact dimension over the algebraic field.
    jac = linear.reshape(36, 1).jacobian(x)
    root = (-1 + sp.sqrt(-3)) / 2
    assert jac.subs(z, root).to_DM(extension=True).rank() == 14

    bb = bb.xreplace(sub)
    schur = reduce_matrix(cc + gamma_value*volume - bb.T*reduce_matrix(aa.inv())*bb)

    def certify(substitution, variables, ideal_generators):
        residual = list(dict.fromkeys(schur.xreplace(substitution)))
        ring_vars = (*variables, z)
        def basis(equations):
            return sp.groebner([*equations, cyclo], *ring_vars, domain=sp.QQ, order="grevlex")
        assert basis(residual) == basis(ideal_generators)

    certify({b: 1}, (h, f, e, d, c, a), [48*h+2*z+1, f, e, d, c, a])
    certify({b: 0, a: 1}, (h, f, e, d, c), [h, f, e, d, 16*c**2-1])
    certify({b: 0, a: 0, f: 1}, (h, e, d, c), [1])
    certify({b: 0, a: 0, f: 0, h: 1}, (e, d, c), [1])
    # Remaining locus a=b=f=h=0 is invariant under rescaling the fourth generator.
    t = sp.symbols("t", nonzero=True)
    lift = sp.kronecker_product(sp.diag(1, 1, 1, t), sp.diag(1, 1, 1, t))
    sym_lift = (sym.T * sym).inv() * sym.T * lift * sym
    alt_lift = (alt.T * alt).inv() * alt.T * lift * alt
    weights = dict(zip((a,b,c,d,e,f,h), (a/t,b/t,c,d,e,t*f,t*h)))
    assert reduce_matrix(sym_lift*bb*alt_lift.T/t - bb.xreplace(weights)) == sp.zeros(6)
    assert reduce_matrix(sym_lift*aa*sym_lift.T/t - aa) == sp.zeros(6)
    assert reduce_matrix(alt_lift*(cc+gamma_value*volume)*alt_lift.T/t-cc-gamma_value*volume) == sp.zeros(6)

    for sign in (1, -1):
        point = {a: 1, b: 0, c: sp.Rational(sign, 4), d: 0, e: 0, f: 0, h: 0}
        rr = reduce_matrix(rel.subs(lam, lam_value).xreplace(sub).xreplace(point))
        words = [(0,1), (1,2), (2,0)]
        if sign == -1:
            words = [(j,i) for i,j in words]
        for i,j in words:
            assert any(
                rr[:,k] == sp.eye(16)[:,4*i+j] for k in range(6)
            )
    print("PASS: all markings, seven coefficients, four normalized Schur charts, torus boundary and two relation cycles")


if __name__ == "__main__":
    main()
