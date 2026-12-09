"""Curvature and rank identities for the identically singular horizontal pencil."""
import sympy as sp

from verify_scalar_minus_one_odd_star_horizontal_complete import (
    A, B, C, D, E, F, cos, m, n, o, x, y, z, native,
)


def equal(left,right):
    diff = left-right
    entries = list(diff) if isinstance(diff,sp.MatrixBase) else [diff]
    assert all(sp.expand(entry) == 0 for entry in entries), diff


def binary_support():
    q0 = sp.Matrix([[A,B,0],[B,C,0],[0,0,0]])
    q1 = sp.Matrix([[D,E,0],[E,F,0],[0,0,0]])
    vec = sp.Matrix(3,2,sp.symbols('v:6'))
    sym = sp.Matrix([[A,B,C],[B,D,E],[C,E,F]])
    cur,_ = native(q0,q1,vec,sym,vertical_square=1)
    H,cross,G = cur[:3,:3],cur[:3,3:],cur[3:,3:]
    equal(G,sym-n*q0-o*q1)
    h = H[2,2]
    equal(H,h*z*z.T)
    a,b = vec[2,:]
    combined = (a*q0+b*q1)[:2,:2]
    equal(h.subs({m:a*a,n:a*b,o:b*b}),-combined.det())
    equal(cross[:,2],sp.zeros(3,1))
    equal(cross.trace(),0)
    equal(cross[:2,:2],sp.Matrix([[0,-1],[1,0]])*combined)
    K = sp.BlockMatrix([[q0,-sp.eye(3)],[-sp.eye(3),H]]).as_explicit()
    inverse = sp.BlockMatrix([[-H,-sp.eye(3)],[-sp.eye(3),-q0]]).as_explicit()
    equal(K*inverse,sp.eye(6))


def common_factor():
    a,b,c,d,e,f = sp.symbols('a b c d e f')
    vec = sp.Matrix([[a,d],[b,e],[c,f]])
    q0,q1 = x*z.T+z*x.T,y*z.T+z*y.T
    cur,_ = native(q0,q1,vec,sp.zeros(3),vertical_square=1)
    equal(cur[:3,:3],sp.diag(cos.adjugate(),0))
    cross = cur[:3,3:]
    equal(cross,sp.Matrix([[b,e,-f],[-a,-d,c],[0,0,d-b]]))
    equal(cur[3:,3:],-n*q0-o*q1)
    l1,l2,k,gamma = sp.symbols('l1 l2 k gamma')
    l = sp.Matrix([l1,l2])
    specialized = {a:l1*l1,d:l1*l2,b:l1*l2,e:l2*l2,c:k*l1,f:k*l2}
    equal(cross.subs(specialized),sp.Matrix([l2,-l1,0])*sp.Matrix([[l1,l2,-k]]))
    h = cos.adjugate()*l
    pair = (l.T*h)[0]
    equal((vec[:2,:].subs(specialized)).T*h,pair*l)
    equal((sp.eye(2)-gamma*cos.adjugate()*l*l.T).det(),1-gamma*pair)


def singular_line():
    a,b,c,d,e,f,u = sp.symbols('a b c d e f u')
    pencil = sp.Matrix([[a,b+u,d],[b+u,c,e],[d,e,f]])
    polynomial = sp.Poly(pencil.det(),u)
    equal(polynomial.nth(2),-f)
    equal(polynomial.nth(1).subs(f,0),2*d*e)
    equal(polynomial.nth(0).subs(f,0),2*b*d*e-a*e**2-c*d**2)


if __name__ == '__main__':
    binary_support()
    common_factor()
    singular_line()
    print('PASS binary and common-factor graph curvature, singular kernel pairing and pencil determinant')
