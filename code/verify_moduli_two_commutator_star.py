"""Rank-three star with two alternating relations: rational charts and flat limits."""
import sympy as sp

from verify_moduli_cy_external_components import check_tangent


I = sp.eye(2)
J = sp.Matrix([[0,1],[-1,0]])
V,X,Y,Z = range(4)
eye = sp.eye(16)


def word(i,j):
    return eye[:,4*i+j]


def sym(i,j):
    return word(i,j)+word(j,i)


def comm(i,j):
    return word(i,j)-word(j,i)


def ranks():
    h,d,e = sp.symbols('h d e')
    f = [sym(V,i) for i in (X,Y,Z)]
    k = [comm(Y,Z),comm(Z,X),comm(X,Y)]
    Q = (h*h-1)*word(V,V)+sum((word(i,i) for i in (X,Y,Z)),sp.zeros(16,1))
    full = sp.Matrix.hstack(
        f[0]-k[0]+h*comm(V,Y), f[1]-k[1]-h*comm(V,X), f[2]-k[2], h*f[2]+Q,
        (d-1)*f[0]+e*f[1]+k[0], e*f[0]+((h*h+e*e)/d-1)*f[1]+k[1])
    check_tangent('nonzero square, ternary rank three',full,{h:2,d:3,e:5},
                  (44,43,15,3,17),field=sp.QQ)
    p,b,a = sp.symbols('p b a')
    ratio = (1-p)/(1+p)
    zero = sp.Matrix.hstack(word(V,X)+ratio*word(X,V),word(V,Y)+word(Y,V)/ratio,
                            sym(V,Z), k[0], k[1], k[2]+p*sym(X,Y)+b*word(Z,Z)+a*word(V,V))
    check_tangent('zero square and D=0',zero,{p:3,b:2,a:5},
                  (44,43,14,3,15),field=sp.QQ)


def limits():
    q,t,d,e,f,z,c = sp.symbols('q t d e f z c', nonzero=True)
    B = sp.Matrix([[q,t],[t,(1+t*t)/q]])
    D = sp.Matrix([[d,e],[e,f]])
    A = I+c*z*B.inv()*D
    trace = sp.trace(B.inv()*D)
    assert sp.cancel(A.det()-1-c*z*trace-c**2*z**2*D.det()) == 0
    assert (B.inv()*J*B.inv()-J).applyfunc(sp.cancel).is_zero_matrix
    # Zero coefficient and nonzero D force the transverse horizontal determinant to one.
    m = sp.symbols('m')
    diagL = sp.diag(m,-m,0)
    eigen_eq = [sp.expand(1+diagL[i,i]*diagL[j,j]) for i in range(3) for j in range(i,3)]
    assert eigen_eq == [m**2+1,1-m**2,1,m**2+1,1,1]
    # First-order collision with z=v+s*f. All changes in the six coefficients
    # except the coordinate change are multiples of s^2 after clearing their poles.
    P = sp.Matrix([[0,1],[1,0]])
    D0 = -sp.I*P
    assert D0.det() == 1 and -J*D0 == sp.diag(sp.I,-sp.I)
    u,r = sp.symbols('u r')
    S = I+r*B.inv()*D0/u
    relation = r**2+u*sp.trace(B.inv()*D0)*r-1
    assert sp.cancel(u**2*(S.det()-1-1/u**2)-relation) == 0
    v,x,y,g = sp.eye(4).columnspace()
    tensor = sp.kronecker_product
    s,b0 = sp.symbols('s b0',nonzero=True)
    zz = v+s*g
    square = tensor
    assertion = b0*(square(v,v)+square(zz,zz)-square(v,zz)-square(zz,v))/s**2
    assert (assertion-b0*square(g,g)).applyfunc(sp.cancel).is_zero_matrix
    # Independent combinations k+J e divided by s give the two commutators with g.
    kk = sp.Matrix.hstack(tensor(y,zz)-tensor(zz,y),tensor(zz,x)-tensor(x,zz))
    ee = sp.Matrix.hstack(tensor(v,x)-tensor(x,v),tensor(v,y)-tensor(y,v))
    residual = (kk+ee*J.T)/s
    assert (residual-sp.Matrix.hstack(tensor(y,g)-tensor(g,y),
                                      tensor(g,x)-tensor(x,g))).applyfunc(sp.cancel).is_zero_matrix


if __name__ == '__main__':
    limits()
    ranks()
    print('PASS star, nilpotent collision and the two ambient uniqueness tests')
