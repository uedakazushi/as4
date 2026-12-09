"""Continuous coefficient model of the four Q_xp lifts, over QQ."""
import sympy as sp

from moduli_tangent import build_tangent_data, rank_minor, relation_matrix


def relations(i, z, epsilon, c):
    e = (z + 1)/i
    o = z/i
    beta = i**2*(z - 1)/(z*(z + 1))
    return relation_matrix([
        {(0,3): 1, (3,0): 1},
        {(0,1): 1, (1,0): -1, (0,0): -e},
        {(0,3): 1, (3,0): -1, (1,3): -i, (3,1): -i},
        {(0,2): 1, (2,0): -1, (0,1): i, (1,0): i},
        {(2,3): e, (3,2): e, (1,3): 2, (3,1): -2},
        {(1,2): 1, (2,1): -1, (0,0): -(c+e),
         (0,2): -o, (2,0): -o, (1,1): -o*beta, (3,3): -o*epsilon},
    ])



def diagonal_relations(ell, v, d, f, h):
    """Use (x,w,p0,q) as row labels, in the same positions as (x,y,p,q)."""
    return relation_matrix([
        {(1,0):1, (0,1):-ell}, {(3,0):1, (0,3):1},
        {(3,1):1, (1,3):-v}, {(2,0):1, (0,2):-1/ell},
        {(2,3):1, (3,2):-v},
        {(2,1):1, (1,2):-d, (0,0):-f, (3,3):-h},
    ])


def check_quantum_plane_deformation():
    ell, z = sp.symbols('ell z')
    g, k, B, P, G = -(z+1), -2, 2, -(z+1), -(z-1)/(z+1)
    E, h = (z-1)*(z+1), -z
    s, a = ell-1, 1/ell
    v, M = -(1+s*k/g), B/(ell-a)
    N, d = (P-M*g)/(1-a), 1-G/M
    b = -g*(G*ell+G-B)/(B*ell)
    F = (P*ell-B*g)*(G*ell+G-B)/B
    J = k*ell*(-P*ell-P+B*g-B*k)/(g*(ell+1))
    K = -B*k*ell*(2*g+s*k)/(g**2*(ell+1))
    f = E+N*(d*g+b)
    split = diagonal_relations(ell, v, d, f, h)
    basis = sp.eye(4)
    basis[0,1], basis[0,2], basis[1,2] = g/s, -N, -M
    image = sp.kronecker_product(basis,basis)*split
    regular = relation_matrix([
        {(1,0):1, (0,1):-ell, (0,0):-g}, {(3,0):1, (0,3):1},
        {(3,1):1, (1,3):-v, (0,3):k},
        {(2,0):1, (0,2):-a, (0,0):-P, (0,1):-B},
        {(2,3):1, (3,2):-v, (0,3):-J, (1,3):-K},
        {(2,1):1, (1,2):-d, (0,2):-b, (0,0):-E, (0,1):-F,
         (1,1):-G, (3,3):-h},
    ]).applyfunc(sp.cancel)
    pivots = [4,12,13,8,11,9]
    assert regular[pivots,:] == sp.eye(6)
    column_change = image[pivots,:]
    assert sp.cancel(column_change.det()) == 1
    assert (image-regular*column_change).applyfunc(sp.cancel).is_zero_matrix
    nil = relations(sp.Integer(1),z,1,0)
    assert sp.cancel(nil[pivots,:].det()) != 0
    assert (nil-regular.subs(ell,1)*nil[pivots,:]).applyfunc(sp.cancel).is_zero_matrix
    print('PASS: full six-plane deformation and unit minor at the Jordan fiber')


def check_diagonal_component():
    ell, v, d = sp.symbols('ell v d')
    family = diagonal_relations(ell,v,d,1,1)
    point = {ell:2, v:3, d:5}
    data = build_tangent_data(family.subs(point),
                              [family.diff(s).subs(point) for s in (ell,v,d)])
    saturated = data['orbit'].row_join(data['parameters'])
    assert (data['theta']*saturated).is_zero_matrix
    assert data['mu'].rank() == 44 and data['parameters'].rank() == 3
    for name, matrix, dimension in [('theta',data['theta'],43),
                                     ('orbit',data['orbit'],14),
                                     ('saturated',saturated,17)]:
        minor = rank_minor(matrix)
        assert minor['rank'] == dimension
        print('diagonal', name, minor)


def main():
    i, z, epsilon, c, s, t, d = sp.symbols("i z epsilon c s t d")
    r = relations(i, z, epsilon, c)
    e, o = (z+1)/i, z/i
    pivot = r.extract([3,1,12,8,11,9], range(6)).det()
    assert sp.cancel(pivot/e) == -2
    basis = sp.diag(1,s,1,t)
    scaled = relations(s*i, z, epsilon*t**2, c/s)
    assert (sp.kronecker_product(basis,basis)*r -
            scaled*sp.diag(t,s,t,1,s*t,s)).applyfunc(sp.cancel).is_zero_matrix
    # In the shear only the last column uses [y,x], removed with column two.
    shear = sp.eye(4)
    shear[0,2] = d
    image = sp.kronecker_product(shear,shear)*r
    shifted = relations(i, z, epsilon, c+d*(e+2*o))
    difference = sp.Matrix(image-shifted)
    difference[:,4] -= e*d*r[:,0]
    difference[:,5] += d*r[:,1]
    assert difference.applyfunc(sp.cancel).is_zero_matrix

    # On the dense i=epsilon=1 slice z is the rational quotient parameter.
    family = r.subs({i:1, epsilon:1, c:0})
    data = build_tangent_data(family.subs(z,2), [family.diff(z).subs(z,2)])
    saturated = data['orbit'].row_join(data['parameters'])
    assert (data['theta']*saturated).is_zero_matrix
    kappa = -(1 + (z-1)/(z+1))/z
    nilpotent = sp.zeros(4,4)
    nilpotent[0,1], nilpotent[1,2] = 1, kappa
    twist_direction = -sp.kronecker_product(sp.eye(4),nilpotent)*family
    twisted = build_tangent_data(family.subs(z,2),
                                 [family.diff(z).subs(z,2),twist_direction.subs(z,2)])
    twisted_saturated = twisted['orbit'].row_join(twisted['parameters'])
    assert (twisted['theta']*twisted_saturated).is_zero_matrix
    assert data['mu'].rank() == 44
    for label, matrix, rank in [('theta', data['theta'], 43),
                                ('orbit', data['orbit'], 14),
                                ('saturated', saturated, 15),
                                ('with unipotent twist', twisted_saturated, 16)]:
        minor = rank_minor(matrix)
        assert minor['rank'] == rank
        print(label, minor)


def check_positive_component():
    ell, v, d, m, z, b = sp.symbols('ell v d m z b')
    family = diagonal_relations(ell,v,d,1,1)
    family[3,1] = -1  # qx = xq
    family[3,5] = -m  # mixed xq term in the binary quadratic form
    point = {ell:2, v:3, d:5, m:7}
    data = build_tangent_data(family.subs(point),
                              [family.diff(s).subs(point) for s in (ell,v,d,m)])
    saturated = data['orbit'].row_join(data['parameters'])
    assert (data['theta']*saturated).is_zero_matrix
    assert data['mu'].rank() == 44 and data['parameters'].rank() == 4
    for name, matrix, dimension in [('theta',data['theta'],42),
                                     ('orbit',data['orbit'],14),
                                     ('saturated',saturated,18)]:
        minor = rank_minor(matrix)
        assert minor['rank'] == dimension
        print('positive', name, minor)

    sign = sp.diag(1,1,1,-1)
    twisted = sp.kronecker_product(sp.eye(4),sign)*diagonal_relations(ell,v,d,1,-1)
    assert (twisted-family.subs({v:-v,m:0})*sp.diag(1,1,1,1,-1,1)).is_zero_matrix
    nil = relations(sp.Integer(1),z,1,0)
    N = sp.zeros(4,4)
    N[0,1], N[1,2] = 1, -(1+(z-1)/(z+1))/z
    twisted = sp.kronecker_product(sp.eye(4),sign*(sp.eye(4)-b*N+b**2*N**2/2))*nil
    point = {z:2,b:0}
    data = build_tangent_data(twisted.subs(point),
                              [twisted.diff(s).subs(point) for s in (z,b)])
    saturated = data['orbit'].row_join(data['parameters'])
    assert (data['theta']*saturated).is_zero_matrix
    assert rank_minor(data['theta'])['rank'] == 42
    assert rank_minor(saturated)['rank'] == 16
    print('PASS: sign twist, unique local carrier and two-parameter twist image')


if __name__ == '__main__':
    main()
    check_quantum_plane_deformation()
    check_diagonal_component()
    check_positive_component()
