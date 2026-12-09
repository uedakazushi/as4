"""Six relative automorphism images in the mixed rank-five xp charts, over QQ."""
import sympy as sp

from moduli_tangent import build_tangent_data, relation_matrix
from verify_moduli_mixed_five_xp_closure import diagonal_relations, relations


def twist(z, coefficient, epsilon, b, j, multiplier):
    """In normalized coordinates N(y)=x, N(p)=kappa*y; j adds x to p."""
    kappa = -2/(z+1)
    inverse = sp.eye(4)
    inverse[0,1] = -b
    inverse[1,2] = -kappa*b
    inverse[0,2] = kappa*b**2/2-j
    inverse[3,3] = 1/multiplier
    return sp.kronecker_product(sp.eye(4),inverse)*relations(sp.S.One,z,epsilon,coefficient)


def verify_rank(label, family, coordinates, values, expected):
    point = dict(zip(coordinates, values))
    data = build_tangent_data(family.subs(point),
                              [family.diff(s).subs(point) for s in coordinates])
    saturated = data['orbit'].row_join(data['parameters'])
    assert (data['theta']*saturated).is_zero_matrix
    matrices = [data['theta'], data['orbit'], saturated]
    # The field is QQ, and each pivot block is a nonsingular rational matrix.
    for name, matrix, rank in zip(['theta','orbit','saturated'],matrices,expected):
        exact = matrix.to_DM()
        pivots = exact.rref()[1]
        assert len(pivots) == rank
        rows = exact.extract(range(matrix.rows),pivots).transpose().rref()[1]
        determinant = exact.extract(rows,pivots).det()
        assert determinant
        print(label, name, rank, determinant)


def check_triple_collision():
    t,c,epsilon,b,j = sp.symbols('t c epsilon b j')
    g = -sp.Rational(2,3)
    z0 = -sp.Rational(1,3)
    E, h = -c-sp.Rational(8,9), epsilon/3
    L, U = 1+g*t, -1+2*t
    A = 1/L
    Z = (A+g*E*t**3)/L
    # Order the eigenletters (X0,X1,X2,q) and specialize in (x,y,p,q).
    diagonal = relation_matrix([
        {(1,0):1, (0,1):-L}, {(2,0):1, (0,2):-A},
        {(3,0):1, (0,3):1}, {(3,1):1, (1,3):-U}, {(3,2):1, (2,3):-1/U},
        {(2,1):1, (1,2):-Z, (3,3):-g*t**3*h},
    ])
    basis = sp.Matrix([[1,1,1,0],[0,t,-t,0],[0,0,g*t**2,0],[0,0,0,1]])
    assert basis.det() == g*t**3
    image = sp.kronecker_product(basis,basis)*diagonal
    regular = relation_matrix([
        {(1,0):1, (0,1):-L, (0,0):-g},
        {(2,0):1, (0,2):-A, (0,0):-g/L, (0,1):-(1+A)},
        {(3,0):1, (0,3):1}, {(3,1):1, (1,3):-U, (0,3):-2},
        {(3,2):1, (2,3):-1/U, (0,3):-(1/U+U+2)/(g*t**2),
         (1,3):(1/U-U)/(g*t)},
        {(2,1):1, (1,2):-Z, (0,2):-(Z-A)/t, (0,1):-(Z-A)/t,
         (1,1):-(1-Z)/(g*t), (0,0):-E, (3,3):-h},
    ]).applyfunc(sp.cancel)
    pivots = [4,8,12,13,14,9]
    assert regular[pivots,:] == sp.eye(6)
    assert sp.factor(image[pivots,:].det()) != 0
    assert (image-regular*image[pivots,:]).applyfunc(sp.cancel).is_zero_matrix
    original = relations(sp.S.One,z0,epsilon,c)
    assert sp.factor(original[pivots,:].det()) != 0
    assert (original-regular.subs(t,0)*original[pivots,:]).applyfunc(sp.cancel).is_zero_matrix

    qscale = sp.Symbol('qscale')
    dprime = j+b**2/g
    h1, h2 = 1+b*t, 1-b*t+g*dprime*t**2
    lift = (basis*sp.diag(1,h1,h2,qscale)*basis.inv()).applyfunc(sp.cancel)
    expected = sp.eye(4)
    expected[0,1], expected[0,2], expected[1,2] = b,dprime,2*b/g
    expected[3,3] = qscale
    assert (lift.subs(t,0)-expected).applyfunc(sp.cancel).is_zero_matrix
    # For a nonzero square tail its defining coefficient is fixed by H
    # exactly when qscale^2=h1*h2, with either simple root at the origin.
    twisted = sp.kronecker_product(sp.eye(4),sp.diag(1,1/h1,1/h2,1/qscale))*diagonal
    u1, v1, ell1 = -qscale, h1/L, qscale/(h1*U)
    diagonal_q = diagonal_relations(ell1,v1,Z*h1/h2,g*t**3*h*h1/qscale,0)
    diagonal_q[3,1] = -u1
    diagonal_q[14,4] = -v1/u1**2
    # Relabel (x,w,p0,q)=(q,X1,X2,X0).
    perm = sp.eye(4)[:,[3,1,2,0]]
    comparison = sp.kronecker_product(perm,perm)*diagonal_q
    change = comparison[pivots,:].inv()*twisted[pivots,:]
    assert sp.factor(change.det()) != 0
    for entry in twisted-comparison*change:
        numerator = sp.cancel(entry).as_numer_denom()[0]
        assert sp.rem(numerator,qscale**2-h1*h2,qscale) == 0
    print('PASS: three eigenlines, six unit pivots, full exceptional coefficients and automorphism lifts')


def main():
    z,b,j,c,r = sp.symbols('z b j c r')
    z0 = -sp.Rational(1,3)
    for sign in (sp.S.One,-sp.S.One):
        verify_rank(f'ordinary sign {sign}',twist(z,0,1,b,0,sign),[z,b],[2,0],
                    (43 if sign==1 else 42,14,16))
        verify_rank(f'exceptional sign {sign}',twist(z0,c,1,b,j,sign),[c,b,j],[2,3,5],
                    (43 if sign==1 else 42,13,16))
    verify_rank('torus',twist(z,0,0,b,0,r),[z,b,r],[2,3,5],(43,13,16))
    verify_rank('torus intersection',twist(z,0,0,b,0,r),[z,b,r],[2,0,5],(43,13,16))
    verify_rank('exceptional torus',twist(z0,c,0,b,j,r),[c,b,j,r],[2,3,5,7],(42,12,16))

    ell,v,d,u = sp.symbols('ell v d u')
    family = diagonal_relations(ell,v,d,1,0)
    family[3,1] = -u
    family[14,4] = -v/u**2
    verify_rank('single square',family,[ell,v,d,u],[2,3,5,7],(43,13,17))
    sign = sp.diag(1,1,1,1/r)
    source = diagonal_relations(ell,v,d,1,0)
    image = sp.kronecker_product(sp.eye(4),sign)*source
    target = family.subs({u:-1/r,v:v/r},simultaneous=True)
    assert (image-target*sp.diag(1,1,1,1,1/r,1)).applyfunc(sp.cancel).is_zero_matrix


if __name__ == '__main__':
    main()
    check_triple_collision()
