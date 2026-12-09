"""Verify the pencil identity in all twelve entries and the two pure residual images."""
import sympy as sp
from verify_scalar_minus_one_odd_star_horizontal_complete import native, m, n, o


def symmetric(letters):
    a,b,c,d,e,f = sp.symbols(letters)
    return sp.Matrix([[a,b,c],[b,d,e],[c,e,f]])


def zero(matrix):
    assert all(sp.expand(entry) == 0 for entry in matrix)


def verify():
    q0 = symmetric('a:f')
    q1 = symmetric('p:u')
    P = n*q0+o*q1
    A0 = symmetric('A:F')
    cur,_ = native(q0,q1,sp.zeros(3,2),A0,vertical_square=1)
    H = cur[:3,:3]
    zero(cur[:3,3:])
    zero(cur[3:,3:]-A0+P)
    polarization = (q0+q1).adjugate()-q0.adjugate()-q1.adjugate()
    zero(H+m*q0.adjugate()+n*polarization+o*q1.adjugate())

    lam = sp.Symbol('lam')
    coeff = sp.Poly((q0+lam*q1).det(),lam)
    constant = -sum(weight*coeff.nth(i) for i,weight in enumerate((m*n,n*n,n*o,o*o)))
    zero(H*P-constant*sp.eye(3)+(m*o-n*n)*q0.adjugate()*q1)

    I = sp.eye(3)
    K = sp.BlockMatrix([[A0,-I],[-I,H]]).as_explicit()
    zero(K*I.col_join(A0)-sp.zeros(3).col_join(H*A0-I))
    zero(K*H.col_join(I)-(A0*H-I).col_join(sp.zeros(3)))


if __name__ == '__main__':
    verify()
    print('PASS general ternary adjugate identity, original graph curvature and both pure images')
