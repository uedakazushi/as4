"""A scalar Sklyanin--Ore degeneration to the curved unipotent Jordan 211 row."""
import sympy as sp

from verify_quadruple31_quarter import coordinate_basis


def main():
    s,B,T = sp.symbols('s B T')
    a,u,b,c = [sp.eye(4)[:,j] for j in range(4)]
    def mul(x,y):
        return sp.kronecker_product(x,y)
    def comm(x,y):
        return mul(x,y)-mul(y,x)
    def sym(x,y):
        return (mul(x,y)+mul(y,x))/2
    target = sp.Matrix.hstack(
        comm(b,c)-mul(a,a),comm(c,a),comm(a,b),comm(u,a)+mul(a,a)/4,
        comm(u,b)-(B-sp.Rational(1,4))*mul(a,b)-T*mul(c,c),
        comm(u,c)+(B+sp.Rational(1,4))*mul(a,c)+mul(b,b))
    rows = list(target.subs({T:0,B:0}).T.rref()[1])
    pivot = target[rows,:]
    assert sp.expand(pivot.det()) in (1,-1)
    def same_span(columns):
        assert (columns - target*pivot.inv()*columns[rows,:]).applyfunc(sp.expand).is_zero_matrix

    # Restore the actual unipotent Nakayama by the right twist on relations.
    basis,_ = coordinate_basis((2,1,1),1)
    data = {0:1,14:1,18:1,13:-1,19:1,27:T,17:B}
    quartic = (basis*sp.Matrix([data.get(j,0) for j in range(basis.cols)])).reshape(16,16)
    right = sp.eye(4)
    right[0,1] = -sp.Rational(1,4)
    curved = sp.kronecker_product(sp.eye(4),right)*quartic
    same_span(curved)
    assert curved.subs({T:0,B:0}).rank() == 6

    h = 1-s/4
    d = a+s*u
    base = [comm(b,c)-mul(a,a)+s*B*sym(b,c),
            comm(c,a)+s*mul(b,b)+s*B*sym(c,a),
            comm(a,b)+s*T*mul(c,c)+s*B*sym(a,b)]
    outer = [mul(d,j)-h*mul(j,d) for j in (a,b,c)]
    total = sp.Matrix.hstack(*base,outer[0]/s,(outer[1]-base[2])/s,
                             (outer[2]+base[1])/s).applyfunc(sp.cancel)
    assert all(sp.denom(entry).is_number for entry in total)
    special = total.subs(s,0)
    same_span(special)
    assert sp.expand(special[rows,:].det()) in (1,-1)

    p,q,r3 = 1+s*B/2,-1+s*B/2,-s**2*T
    discriminant = sp.Poly((p**3+q**3+r3)**3-27*p**3*q**3*r3,s)
    assert discriminant.nth(0) == discriminant.nth(1) == 0
    assert discriminant.nth(2) == -27*T
    print('PASS original cyclic coefficients, six regular specializations, Sklyanin discriminant')


if __name__ == '__main__':
    main()
