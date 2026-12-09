"""Curvature and residual matrices, including isotropic and singular pencil charts."""
import sympy as sp
from verify_scalar_minus_one_odd_star_horizontal_complete import (
    m,n,o,x,y,z,native,
)
from verify_scalar_minus_one_odd_star_graph_uncoupled import symmetric,zero


def cross(v):
    a,b,c=v
    return sp.Matrix([[0,-c,b],[c,0,-a],[-b,a,0]])


def verify():
    Q,S=symmetric('a:f'),symmetric('p:u')
    V=sp.Matrix(3,2,sp.symbols('v:6'))
    A=symmetric('A:F')
    j,k=sp.symbols('j k')
    cur,_=native(Q,S,V,A,k,j)
    zero(cur[:3,3:]-cross(V[:,0])*Q-cross(V[:,1])*S)
    zero(cur[3:,3:]-A+(m*j+n*k)*Q+(n*j+o*k)*S)
    v=sp.Symbol('v',nonzero=True)
    square=x*x.T
    V=(v*x).row_join(sp.zeros(3,1))
    cur,_=native(square,S,V,A,k,j)
    H=cur[:3,:3]
    zero(cur[:3,3:])
    zero(H.subs(n,0)+o*S.adjugate())
    zero(H.subs(o,0)*x)
    J=sp.Matrix([[m,n],[n,0]])
    zero(V*J.inv()*V.T)
    # Eliminating the nonsingular horizontal curvature and the second pencil row.
    h=o*k+1/(o*S.det())
    G=cur[3:,3:].subs(n,0)
    zero((A+S/(o*S.det())-G-m*j*square-h*S).applyfunc(sp.cancel))
    # Singular remaining pencil member S=yz+zy; its block meets the mixed vector.
    S=y*z.T+z*y.T
    cur,_=native(square,S,V,A,k,j)
    zero(cur[:3,:3].subs(n,0)-o*square)
    g=sp.Symbol('g')
    small=sp.Matrix([[m*j+g,-1,v],[-1,o,0],[v,0,m]])
    assert small.extract([0,1],[1,2]).det()==-o*v


if __name__=='__main__':
    verify()
    print('PASS marked curvature, square coupling, both Schur branches and the singular minor')
