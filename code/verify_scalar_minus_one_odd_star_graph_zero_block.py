"""Native graph-pencil curvature, relations and the isomorphism action."""
import sympy as sp
from verify_scalar_minus_one_odd_star_horizontal_complete import (
    A, B, C, D, E, F, m, n, o, x, y, native,
)


def curvature_and_relations():
    X,Y,Z,U,V,W = sp.symbols('X Y Z U V W')
    q0 = sp.Matrix([[A,B,X],[B,C,Y],[X,Y,Z]])
    q1 = sp.Matrix([[D,E,U],[E,F,V],[U,V,W]])
    vec = sp.Matrix.hstack(x,y)
    cv,source = native(q0,q1,vec,sp.zeros(3),vertical_square=1)
    assert (cv[3:,3:]+n*q0+o*q1).applyfunc(sp.expand).is_zero_matrix
    assert cv[:3,3:] == sp.Matrix([[U,V,W],[-X,-Y,-Z],[B-D,C-E,Y-U]])
    assert (cv[:3,:3].subs({n:0,o:0})+m*q0.adjugate()).applyfunc(sp.expand).is_zero_matrix
    graph = source.subs(dict.fromkeys((X,Y,Z,U,V,W,m,n,o),0))
    indices = [0,1,2,3,4,7]
    expected = [
        {0:A,1:B,4:B,5:C,6:-1,9:1},
        {0:D,1:E,2:1,4:E,5:F,8:-1,15:1},
        {1:-1,4:1},{3:1,12:1},{7:1,13:1},
        {3:B-D,12:D-B,7:C-E,13:E-C,11:-1,14:-1},
    ]
    for i,terms in zip(indices,expected):
        assert graph[:,i] == sp.Matrix([terms.get(j,0) for j in range(16)])
    assert graph[:,5] == -graph[:,3] and graph[:,6] == -graph[:,4]
    assert graph[:,8] == (D-B)*graph[:,2]
    assert graph[:,9] == (E-C)*graph[:,2] and graph[:,10].is_zero_matrix


def isomorphism_action():
    X,Y,r = sp.symbols('X Y r')
    p,b,e = sp.symbols('p b e',nonzero=True)
    q0 = A*X**2+2*B*X*Y+C*Y**2
    q1 = D*X**2+2*E*X*Y+F*Y**2
    sub = {X:p*X+r*Y,Y:b*Y}
    q0p = q0.subs(sub,simultaneous=True)/(b*e)
    q1p = (q1.subs(sub,simultaneous=True)+e*r*q0p)/(p*e)
    correction = sp.diff(q0,Y)-sp.diff(q1,X)
    assert sp.cancel(correction.subs(sub,simultaneous=True)-
                     e*(sp.diff(q0p,Y)-sp.diff(q1p,X))) == 0
    shear = {p:1,b:1,e:1}
    fixed = {A:0,B:0,D:0,E:-C/2}
    assert sp.expand((q0p.subs(shear)-q0).subs(fixed)) == 0
    assert sp.expand((q1p.subs(shear)-q1).subs(fixed)) == 0


if __name__ == '__main__':
    curvature_and_relations()
    isomorphism_action()
    print('PASS graph-pencil Schur coefficients, native Ore relations and all-parameter change of basis')
