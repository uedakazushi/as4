"""Triple semisimple eigenvalue and rank-one unipotent: degenerations over Q(s)."""
import sympy as sp

from verify_moduli_cy_external_components import check_tangent


def single_square_limit():
    s,A,kappa,u,v,h,k,l = sp.symbols('s A kappa u v h k l', nonzero=True)
    x,y,m,n = sp.eye(4).columnspace()
    p = sp.kronecker_product
    def skew(a,b,c):
        return p(a,b)-c*p(b,a)
    X, Y = x,x+s*y
    pairs = [(m,h,u),(n,k,v)]
    h1,k1 = [d*(1-s*j/2) for _,d,j in pairs]
    h2,k2 = [d/(1-s*j/2) for _,d,j in pairs]
    assert sp.cancel(h1*h2-h**2) == sp.cancel(k1*k2-k**2) == 0
    rows = [(skew(Y,X,1+s*A)-s*kappa*p(m,m))/s, skew(n,m,l)]
    for (b,_,_),d1,d2 in zip(pairs,(h1,k1),(h2,k2)):
        rows += [skew(b,X,d1), (skew(b,Y,d2)-skew(b,X,d1))/s]
    special = [row.applyfunc(sp.cancel).subs(s,0) for row in rows]
    wanted = [skew(y,x,1)-A*p(x,x)-kappa*p(m,m), skew(n,m,l)]
    for b,d,j in pairs:
        wanted += [skew(b,x,d),skew(b,y,d)-d*j*p(x,b)]
    assert special == wanted and sp.Matrix.hstack(*special).rank() == 6


def jordan_limit():
    s,beta = sp.symbols('s beta')
    D = sp.Matrix([[0,0,1],[0,0,0],[0,beta,0]])
    N = sp.Matrix([[0,1,0],[0,0,0],[0,0,0]])
    S = N+s*D
    theta = sp.eye(3)-3*D+6*beta*N
    logtheta = theta-sp.eye(3)-(theta-sp.eye(3))**2/2
    assert D**2 == beta*N and D*N == N*D == sp.zeros(3)
    assert S**2 == s**2*beta*N and S**3 == sp.zeros(3)
    assert logtheta == -3*D+sp.Rational(3,2)*beta*N
    assert sp.Matrix.hstack(S.reshape(9,1), logtheta.reshape(9,1)).rank() == 2


def quantum_exceptional():
    a,A,E = sp.symbols('a A E')
    x,y,z,t = range(4)
    eye = sp.eye(16)
    def w(i,j):
        return eye[:,4*i+j]
    r = sp.Matrix.hstack(
        w(z,x)+w(x,z), w(y,x)-w(x,y)-A*w(x,x)-w(z,z),
        w(y,z)+w(z,y)-E*w(x,z), w(t,x)+a*w(x,t),
        w(t,y)+a*(w(y,t)+(2*A+E+1)*w(x,t)), w(t,z)-a*w(z,t))
    check_tangent('subregular triple, exceptional quantum row', r, {a:2,A:3,E:5},
                  (44,43,13,3,16), field=sp.QQ)


if __name__ == '__main__':
    single_square_limit()
    jordan_limit()
    quantum_exceptional()
    print('PASS six single-square limits, principal deformation and exact exceptional ranks')
