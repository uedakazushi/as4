"""Exact checks of the weight-0011 parabolic Frobenius and Y956 collisions."""
import sympy as sp

from verify_moduli_torus_0011_primitive import J, K

kron = sp.kronecker_product
T = sp.Matrix([[0, 1], [0, 0]])
H = sp.diag(1, -1)
I2 = sp.eye(2)
p, q, h, tau = sp.symbols('p q h tau', nonzero=True)


def un(s):
    return I2+s*T


def reduced_zero(matrix):
    return all(sp.cancel(x) == 0 for x in matrix)


def jordan_three_one():
    nil = kron(T, H)+kron(H, T)
    m = sp.eye(4)+nil
    c, d = un(p), un(-1-p)
    ell = kron(c, d)
    mark = kron(un(h), un(-h))
    assert nil**2 == -2*kron(T, T)
    assert reduced_zero(ell.inv()*m*ell+(m-2*sp.eye(4)).inv())
    assert reduced_zero(mark*m-m*mark)

    # Six relation columns on the CY base and their marked scalar/unipotent twist.
    rel = sp.zeros(16, 6)
    pure_u, pure_v = (c*J).T, d*J
    a, b = m*K, -ell*K
    for i in range(2):
        for j in range(2):
            t = 2*i+j
            rel[4*i+j, 0] = pure_u[i, j]
            rel[4*(i+2)+j+2, 1] = pure_v[i, j]
            rel[4*i+2+j, 2:] = a[t, :]
            rel[4*(2+j)+i, 2:] = b.T[t, :]
    rel = kron(sp.eye(4), sp.diag(un(-h), un(h)/q))*rel
    x, y = p-h, p+h+1
    target_const = h*h-h-p*p-p-1
    assert rel[[0, 1, 4, 5], 0] == sp.Matrix([-x, -1, 1, 0])
    assert reduced_zero(q*rel[[10, 11, 14, 15], 1]-sp.Matrix([y, 1, -1, 0]))
    conversion = -rel[[8, 12, 9, 13], 2:]*rel[[2, 3, 6, 7], 2:].inv()
    target = q*sp.Matrix([[1, x, -y, target_const],
                          [0, 1, 0, 2-y],
                          [0, 0, 1, x+2],
                          [0, 0, 0, 1]])
    assert reduced_zero(conversion-target)

    # Substitute U'=X+tau*U and V'=Y+tau*V into the product-correction family.
    alpha, beta = 1+x*tau, 1+y*tau
    r, s = q*alpha, q/beta
    eta = q*(1+(x+2-y)*tau)
    tail = r+s-q-eta+q*target_const*tau**2
    graph = sp.Matrix([[q, (r-q)/tau, (s-q)/tau, (eta+tail-r-s+q)/tau**2],
                       [0, r, 0, (eta-r)/tau],
                       [0, 0, s, (eta-s)/tau],
                       [0, 0, 0, eta]])
    assert reduced_zero(graph.applyfunc(lambda x: sp.cancel(x).subs(tau, 0))-target)


def jordan_four():
    nil = kron(T, H)+kron(T.T, T)
    ell = kron(un(-1), I2)
    assert [nil.rank(), (nil**2).rank(), (nil**3).rank(), (nil**4).rank()] == [3, 2, 1, 0]
    assert ell.inv()*nil*ell == nil+nil**2+nil**3
    a, x = sp.symbols('a x', nonzero=True)
    c = a+1/a
    polynomial = (x-a)**2*(x-1/a)**2
    # Pullback fixes the double-root divisor, including its nilpotent thickness.
    assert sp.cancel((x-c)**4*polynomial.subs(x, -1/(x-c))-polynomial) == 0


if __name__ == '__main__':
    jordan_three_one()
    jordan_four()
    print('PASS: marked (3,1) products and the cyclic (4) Frobenius deformation.')
