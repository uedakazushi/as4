"""Order-twelve Hesse component, full Grassmann tangent at a good reduction."""
from itertools import product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_moduli_nil22_retwists import theta_ranks


def marked_hesse(p, q, i, omega, field):
    # Alphabet 0,1,2 on the hyperplane, 3 for the Ore variable.
    entries = {}
    weights = (0, 1, 2, 0)

    def orbit(word, value):
        for j in range(4):
            a, b, c, d = word[j:] + word[:j]
            entries[4*a+b, 4*c+d] = value*i**j*omega**(-weights[b])

    for word in product(range(3), repeat=3):
        if len(set(word)) == 1:
            orbit((3,)+word, field.one)
        elif len(set(word)) == 3:
            orbit((3,)+word, p if (word[1]-word[0])%3 == 1 else q)

    z3, z4, z5 = -(1+i)*p*q, field.zero, p+q
    values = (i*(-p*z3-i*p*z4-p*p*z5), i*(-i*q*z3-q*z4+q*q*z5),
              q*z3-p*z4+p*q*z5, z3, z4, z5)
    for word, value in zip(('0012', '0021', '0102', '0111', '0222', '1122'), values):
        orbit(tuple(map(int, word)), value)
    top = DomainMatrix.from_dok(entries, (16, 16), field)
    pivots = top.rref()[1]
    assert len(pivots) == 6
    return top.extract(range(16), pivots)


def two_point_boundaries():
    i = sp.I
    a, b, c, d = sp.eye(4).columnspace()
    # Column basis (x0,x1,x2,t), with g weights (0,1,2,0).
    cases = [
        (
            (b+c, a, d, b),
            (0, -1-i, -1-i, i, 1),
            [
                {'ba':1, 'ab':-i}, {'da':1, 'ad':i},
                {'db':1, 'bd':i, 'aa':-1-i}, {'ca':1, 'ac':-i, 'dd':i-1},
                {'cb':1, 'bc':i, 'bb':1+i, 'ad':-2},
                {'cd':1, 'dc':i, 'bd':2, 'aa':-2},
            ],
        ),
        (
            (c, b, a, d),
            (-1+i, 0, -1+i, -i, 1),
            [
                {'ca':1, 'ac':-i}, {'da':1, 'ad':-i}, {'dc':1, 'cd':-i},
                {'ba':1, 'ab':i, 'cc':-1-i}, {'bc':1, 'cb':-i, 'aa':i-1},
                {'bd':1, 'db':i, 'aa':1+i},
            ],
        ),
    ]
    for basis, coefficients, relations in cases:
        change = sp.Matrix.hstack(*basis).inv()
        old = sp.Matrix(16, 6, lambda row, j:
                        relations[j].get('abcd'[row//4]+'abcd'[row%4], 0))
        new = sp.kronecker_product(change, change)*old
        annihilator = sp.Matrix.hstack(*new.T.nullspace())
        top = sp.zeros(16)
        cubic = sp.zeros(9, 3)

        def orbit(matrix, word, value):
            for exponent in range(4):
                x, y, z, t = word[exponent:]+word[:exponent]
                matrix[4*x+y, 4*z+t] = value*i**exponent

        for x, y, z in product(range(3), repeat=3):
            if x == y == z:
                value = coefficients[x]
            elif len({x,y,z}) == 3:
                value = coefficients[3 if (y-x)%3 == 1 else 4]
            else:
                continue
            cubic[3*y+z, x] = value
            orbit(top, (3,x,y,z), value)

        alpha, beta, gamma, P, Q = coefficients
        assert sp.expand(P*Q*(P**2+Q**2) - alpha*beta*gamma*(P+Q)) == 0
        variables = sp.symbols('z:6')
        correction = sp.zeros(16)
        for word, value in zip(('0012','0021','0102','0111','0222','1122'), variables):
            orbit(correction, tuple(map(int, word)), value)
        pure = [4*x+y for x, y in product(range(3), repeat=2)]
        null = sp.Matrix.hstack(*cubic.T.nullspace())
        restrictions = list(null.T*correction.extract(pure, pure)*null)
        assert sp.linear_eq_to_matrix(restrictions, variables)[0].rank() == 4
        # Recover the actual six relation rows from a single invariant quartic.
        # In the left-cycle convention used above, the row image is unchanged by transpose.
        equations = list(annihilator.T*(top+correction))
        vals = list(sp.linsolve([sp.expand(e) for e in equations], variables))
        assert len(vals) == 1
        point = (top+correction).subs(dict(zip(variables, vals[0])))
        assert point.rank() == 6


def main():
    two_point_boundaries()
    field = sp.GF(97)
    p, q = field(3), field(81)
    zeta = field(5)**8
    assert zeta**6 == -field.one and zeta**4 != 1
    assert p*q*(p*p+q*q) == p+q and (p+q)**3+1 and p != q
    assert 3*p*q*q + p**3 - 1
    assert theta_ranks(marked_hesse(p, q, zeta**3, zeta**4, field)) == (44, 44)
    print("PASS: order-twelve Hesse twists have full Grassmann tangent dimension 16.")


if __name__ == "__main__":
    main()
