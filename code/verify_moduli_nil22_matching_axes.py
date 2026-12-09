"""All-coefficient degeneration of matching axes to the nilpotent (2,2) layer.

Check column operations directly on the full Gram matrix (AX3), invertible
generic-fiber coordinates on (AX1), and the rank-six special fiber. All
identities are in rational function fields or polynomial rings over QQ(i).
"""
import sympy as sp

from moduli_tangent import build_tangent_data, rank_minor, relation_matrix
from verify_moduli_matching_axes_component import matching_gram


def check_zero(matrix):
    assert all(sp.cancel(entry) == 0 for entry in matrix)


def relations(a, b, c, d, alpha, beta, upper, lower, u):
    def word(x, y):
        return sp.kronecker_product(x, y)

    def comm(x, y):
        return word(x, y) - word(y, x)

    def sym(x, y):
        return word(x, y) + word(y, x)

    return sp.Matrix.hstack(
        word(a, a) + word(c, c) + alpha*sym(a, c),
        word(b, b) + word(d, d) + beta*sym(b, d),
        upper*sym(a, c) - 2*comm(b, d),
        lower*comm(a, c) - 2*sym(b, d),
        u*word(a, d) + 2*word(b, c),
        u*word(d, a) - 2*word(c, b),
    )


def check_gram_basis():
    a, b, c, d = (sp.eye(4)[:, i] for i in range(4))
    P, Q, m, n, t, u = sp.symbols('P Q m n t u')
    gram = matching_gram(P, Q, m, n, u, t)
    aa, ac, ad, bb, ca, da = [gram[:, j] for j in (0, 2, 3, 5, 8, 12)]
    lower = 4*Q / ((Q**2 - n**2)*(1+t))
    upper = lower + 2*(P**2-m**2)/P
    derived = sp.Matrix.hstack(aa/P, bb/Q, ac+ca-2*m*aa/P, ac-ca, ad, da)
    expected = relations(a, b, c, d, m/P, n/Q, upper, lower, u)
    check_zero(derived - expected)
    # One convenient minor of the generic basis; no Gram inversion is needed.
    minor = derived.extract([10, 15, 13, 7, 3, 12], range(6))
    assert sp.cancel(minor.det() + 8*u**2) == 0


def check_arc():
    e, A, B, S, T, L = sp.symbols('e A B S T L')
    a, b, c, d = (sp.eye(4)[:, i] for i in range(4))
    alpha, beta = -1-e**2*A/2, -1-e**2*B/2
    upper, lower = e*T, 4/(e*S)
    X = (upper-lower)/2
    Y = 4*X/(upper*lower)
    t = (upper+lower)/(upper-lower)
    # X=P(1-alpha^2), Y=Q(1-beta^2); also valid when L=0.
    assert sp.cancel((t**2-1)*X*Y-4) == 0
    assert sp.cancel(4/(Y*(1+t))-lower) == 0
    assert sp.cancel(2*X+lower-upper) == 0
    assert sp.expand(1-alpha**2) == -e**2*A-e**4*A**2/4
    assert sp.expand(1-beta**2) == -e**2*B-e**4*B**2/4
    basis_change = sp.Matrix.hstack(a, b, a+e*c, b+e*d)
    assert basis_change.det() == e**2

    word = sp.kronecker_product
    for xi in (sp.I, -sp.I):
        u = 2*xi-e*L/2
        columns = relations(a, b, a+e*c, b+e*d, alpha, beta, upper, lower, u)
        r, s, v, w, f, g = [columns[:, j] for j in range(6)]
        # The last triangular operation cancels the residual ba term as well.
        lifted = sp.Matrix.hstack(r/e**2, s/e**2, S*w/4, -v/2/e,
                                  f/2, (g-xi*f+e*L*f/4)/(xi*e))
        lifted = lifted.applyfunc(sp.cancel)
        assert all(sp.denom(z).subs(e, 0) != 0 for z in lifted)
        special = lifted.subs(e, 0)
        expected = sp.Matrix.hstack(
            word(c,c)-A*word(a,a), word(d,d)-B*word(b,b),
            word(a,c)-word(c,a)-S*word(b,b),
            word(b,d)-word(d,b)-T*word(a,a),
            word(b,a)+xi*word(a,b),
            2*(word(d,a)-xi*word(a,d)+xi*word(c,b)-word(b,c))+L*word(a,b))
        check_zero(special-expected)
        # Grassmann chart stays defined near the special fiber for every coefficient.
        assert sp.expand(special.extract([10,15,2,7,4,12], range(6)).det()) == 2
    print('PASS: both signs, all nil22 coefficients, matching-axes Gram basis and special-fiber unit minor')


def transverse_direction():
    """Descend the centered pair of axes through t=e^2 and differentiate there."""
    e, t, A, B, S, T, L = sp.symbols('e t A B S T L')
    xi = sp.I
    k = -L/(4*xi)
    a, b, c, d = (sp.eye(4)[:, j] for j in range(4))
    word = sp.kronecker_product
    aa, bb, cc, dd = (word(x,x) for x in (a,b,c,d))
    ab, ba, cd, dc = (word(x,y) for x,y in ((a,b),(b,a),(c,d),(d,c)))
    ac, ca, bd, db = (word(x,y) for x,y in ((a,c),(c,a),(b,d),(d,b)))
    D, E = word(d,a)-word(b,c), word(a,d)-word(c,b)
    family = sp.Matrix.hstack(
        cc-A*aa, dd-B*bb, ac-ca-S*bb, bd-db-T*aa,
        ba+xi*ab-t*(dc+xi*cd)+k*t*(D+xi*E),
        D-xi*E+k*(ba-xi*ab)-k*t*(dc-xi*cd),
    )
    R = relations(a-e*c,b-e*d,a+e*c,b+e*d,
                  -(1+A*t)/(1-A*t),-(1+B*t)/(1-B*t),
                  2*e*T/(1-A*t),2*(1-B*t)/(e*S),2*xi*(1+k*e)/(1-k*e))
    r, s, v, w, f, g = (R[:, j] for j in range(6))
    # Normalize the even rows modulo the two square relations.
    F, G = (1-k*e)*f/2, (1-k*e)*g/(2*xi)
    adjusted = sp.Matrix.hstack(
        (1-A*t)*r/(4*t), (1-B*t)*s/(4*t),
        (S*w/4-S*t*family[:,1])/(1-B*t),
        -v/(4*e)-T*t*family[:,0]/(1-A*t),
        (F+G)/2, (G-F)/(2*e),
    )
    check_zero((adjusted-family).subs(t,e**2))
    coordinates = [A,B,S,T,L,t]
    values = [sp.Rational(2,5),sp.Rational(3,7),-1,sp.Rational(-2,3),11,0]
    point = dict(zip(coordinates,values))
    field = sp.QQ.algebraic_field(xi)
    data = build_tangent_data(family.subs(point),[family.diff(j).subs(point) for j in coordinates],
                              coefficient_domain=field)
    saturated = data['orbit'].row_join(data['parameters'])
    check_zero(data['theta']*saturated)
    minor = rank_minor(saturated,coefficient_domain=field)
    assert minor['rank'] == 19 and sp.sympify(minor['determinant']) == 266200*xi/81
    print("PASS: integrable transverse direction", minor)


def check_exceptional_twists():
    """Two lifts on u=2xi. One yields symmetric relations, one secant chords."""
    a, b, c, d = [sp.eye(4)[:, j] for j in range(4)]
    al, be, U, V, z = sp.symbols('alpha beta U V z')
    word = sp.kronecker_product
    aa, bb, cc, dd = (word(x, x) for x in (a, b, c, d))
    ab, ba, cd, dc = (word(x, y) for x, y in ((a,b),(b,a),(c,d),(d,c)))
    for xi in (sp.I, -sp.I):
        R = relations(a,b,c,d,al,be,U,V,2*xi)
        for r in (xi, -xi):
            H = sp.Matrix.hstack(c, r*d, a, r*b)
            # H is an automorphism before twisting.
            image = sp.kronecker_product(H,H) * R
            check_zero(image - sp.Matrix.hstack(R[:,0],-R[:,1],R[:,2],-R[:,3],
                                                r/xi*R[:,5],r*xi*R[:,4]))
            twist = sp.kronecker_product(sp.eye(4), H.inv()) * R
            expected = sp.Matrix.hstack(
                word(a,c)+word(c,a)+al*(aa+cc),
                (word(b,d)+word(d,b)+be*(bb+dd))/r,
                U*(aa+cc)-2*(bb-dd)/r, V*(aa-cc)-2*(bb+dd)/r,
                2*xi/r*ab+2*ba, 2*xi*dc-2/r*cd)
            check_zero(twist - expected)
            if r == xi:
                assert all(twist[:, j].reshape(4,4).is_symmetric() for j in range(6))
                continue

            # Coefficients of the diagonal secant forms k(za+c)^2+l(zb+d)^2.
            # Verify inclusion modulo the chord quartic, including cross terms.
            k = -r*U*(z**2-1)/2
            ell = z**2+1-2*al*z
            quartic = ell*(z**2+1-2*be*z) - U/V*(z**2-1)**2
            chord = k*word(z*a+c,z*a+c) + ell*word(z*b+d,z*b+d)
            coeffs = sp.Matrix([k*z,r*ell*z,-r*ell*(z**2-1)/4,
                                k*(z**2-1)/(2*V)])
            difference = (chord-twist[:, :4]*coeffs).applyfunc(sp.factor)
            check_zero(difference-quartic*(bb+dd)/2)
            sample = {al:0, be:0, U:25, V:9}
            roots = [2,-2,sp.Rational(1,2),-sp.Rational(1,2)]
            assert all(quartic.subs(sample).subs(z,t) == 0 for t in roots)
            assert all((k*ell).subs(sample).subs(z,t) != 0 for t in roots)
            coefficients = sp.Matrix.hstack(*(coeffs.subs(sample).subs(z,t) for t in roots))
            assert coefficients.det() != 0
    print('PASS: both special automorphisms lift; Clifford and diagonal secant limits')


def exceptional_image_dimensions():
    """Use the normalized nil family A=S=1, B=q, T=t, xi=i, L=0."""
    q, t = sp.symbols("q t")
    field = sp.QQ.algebraic_field(sp.I)
    point = {q: 3, t: 5}
    for r in (sp.I, -sp.I):
        R = relation_matrix([
            {(2, 2): 1, (0, 0): 1},
            {(3, 3): 1, (1, 1): q},
            {(0, 2): 1, (2, 0): 1, (1, 1): 1/r},
            {(1, 3): 1, (3, 1): 1, (0, 0): r*t},
            {(1, 0): 1, (0, 1): sp.I/r},
            {(3, 0): 1, (0, 3): sp.I/r, (2, 1): sp.I/r, (1, 2): 1},
        ])
        data = build_tangent_data(R.subs(point), [R.diff(j).subs(point) for j in (q,t)],
                                  coefficient_domain=field)
        tangent = data['orbit'].row_join(data['parameters'])
        check_zero(data['theta']*tangent)
        for label, matrix, expected in [('orbit', data['orbit'], 15),
                                        ('saturated', tangent, 17),
                                        ('theta', data['theta'], 36)]:
            minor = rank_minor(matrix, coefficient_domain=field)
            assert minor['rank'] == expected
            print(f"PASS: r={r}, {label} {minor}")


if __name__ == '__main__':
    check_gram_basis()
    check_arc()
    transverse_direction()
    check_exceptional_twists()
    exceptional_image_dimensions()
