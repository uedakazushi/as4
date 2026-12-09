"""Rank-two star graph: one rational Schur chart for all regular or singular pairings."""
import sympy as sp

from verify_moduli_cy_external_components import check_tangent
from verify_scalar_minus_one_odd_star_graph_diagonal_nonzero import matrix, original


def rational_chart():
    A,B,C,D,m,n,o = sp.symbols('A B C D m n o')
    q = sp.Matrix([[A,B],[B,C]])
    r = sp.Matrix([[B,C],[C,D]])
    J = sp.Matrix([[m,n],[n,o]])
    eta,delta,chi = r.det(),q.det(),A*D-B*C
    U = m*delta+n*chi+o*eta
    L = m*q+n*r
    t = eta*J.det()/U
    g = (t-L[1,1])/L.det()
    alpha,beta = (sp.Matrix([-L[1,1],L[0,1]])/(eta*J.det())-g*sp.Matrix([m,n])/t)
    schur = (t*alpha+g*m)*q+(t*beta+g*n)*r-t*J.inv()+sp.diag(1,0)
    assert all(sp.cancel(a)==0 for a in schur)
    assert sp.cancel((g+alpha)*(-U)-1)==0
    # At the anti-diagonal point all divided factors are units because eta*chi != 0.
    at = {m:0,n:1,o:0}
    ga = sp.cancel(g.subs(at))
    assert sp.cancel(ga+1/chi+D/eta)==0
    assert sp.cancel(alpha.subs(at)-D/eta)==0
    assert sp.cancel(beta.subs(at)+(C+1)/eta+D*chi/eta**2)==0


def singular_points():
    c,d,k,j,s = sp.symbols('c d k j s')
    # Swap x,y and reflect z; the upper shear preserves J=diag(0,1).
    for A,B,C,D,u,k0,g0 in ((d,c,0,1,1,1+1/c,-1/c),(d,0,1,0,-c/2,c,1)):
        A1 = A+3*u*B+3*u*u*C+u**3*D
        B1,C1 = B+2*u*C+u*u*D,C+u*D
        eta0 = B1*D-C1**2
        assert C1==1 and sp.cancel(B1/eta0-k0)==sp.cancel(-1/eta0-g0)==0
        Cs = (1-s**2*B1**2*j)/(1-s**2*A1*j)
        delta,eta = A1*Cs-B1**2,B1*D-Cs**2
        gs = -1/(s*delta+eta)-s*j
        v = Cs+gs*s*delta
        assert sp.cancel(v*(s*delta+eta)-eta)==0
        assert sp.cancel(gs.subs(s,0)-g0)==0


def tangent():
    A,B,C,D = sp.symbols('A B C D')
    delta,eta = A*C-B**2,B*D-C**2
    j,k = (C-1)/delta,B/eta
    g = -1/(delta+eta)-j
    point = {A:2,B:3,C:5,D:7}
    relations = matrix(original(A,B,C,D,j,k,g))
    # The (IDC) norm condition with ell^2=mu*L, w^2=-1-G.
    mu,L = C/eta, (delta+eta)/eta
    G,N = g/mu, 1+delta*g/C
    ell2 = mu*L
    norm = 4*G**2+(1+G)*((1-G)*B*mu/(C*N)+D*N*ell2)**2/ell2
    assert sp.cancel(norm.subs(point)) != 0
    check_tangent('two independent graph columns',relations,point,(44,41,15,4,19),field=sp.QQ)


if __name__ == '__main__':
    rational_chart()
    singular_points()
    tangent()
    print('PASS both invertible-pairing charts and all rank-one pairing limits')
