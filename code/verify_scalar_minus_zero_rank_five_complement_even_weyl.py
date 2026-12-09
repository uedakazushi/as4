"""Even split complement with nonzero internal pairings, in native coordinates."""
from itertools import combinations, combinations_with_replacement, product

import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_pure import EPS, J, cross


def equal(left, right):
    if isinstance(left, sp.MatrixBase):
        assert left.shape == right.shape
        for entry in left - right:
            assert sp.cancel(entry) == 0
    else:
        assert sp.cancel(left - right) == 0


def native():
    beta, gamma, m, n, r, h, z_self = sp.symbols("beta gamma m n r h s")
    u, v, w = sp.symbols("u v w")
    A = sp.Matrix([[u,v],[v,w]])
    P = sp.diag(beta,gamma)
    off = sp.Matrix([[0,1],[1,0]])
    L = sp.diag(A,P)
    forms = []
    for i,j in cross:
        t = sp.zeros(4)
        t[i,j] = t[j,i] = 1
        forms.append(t)
    forms.extend((sp.diag(sp.zeros(2),off),L))

    def traceless(a,b,c):
        return sp.Matrix([[a,b],[c,-a]])
    X,Y,Z = [traceless(*sp.symbols(f"{name}:3")) for name in ("a","b","c")]
    M = X.row_join(Y).col_join(Z.row_join(-X))
    S = sp.diag(J*M+h*J, sp.Matrix([[z_self,m],[m,n]]))
    pairs = list(combinations_with_replacement(range(4),2))
    B = sp.Matrix([[form[i,j] for form in forms] for i,j in pairs])
    gram = B*S*B.T
    def coefficient(i,j,k,l):
        return gram[pairs.index(tuple(sorted((i,j)))),pairs.index(tuple(sorted((k,l))))]
    def curvature(row,col):
        i,j = row
        k,l = col
        return sp.expand(coefficient(i,l,j,k)-coefficient(i,k,j,l))

    skew = list(combinations(range(4),2))
    equal(sp.Matrix([curvature(row,(2,3)) for row in skew]),
          sp.Matrix([-2*h,0,0,0,0,z_self-beta*gamma*n]))
    equal(curvature((0,1),(0,1)), -n*A.det())
    K = sp.diag(1,r)
    block = sp.Matrix([[curvature(row,col) for col in cross] for row in cross]).subs(h,0)
    equal(block, J*M-sp.kronecker_product(A,m*off+n*P))
    D = sp.diag(1,-1)
    W = sp.Matrix([[m,gamma*n],[-beta*n,-m]])
    equal(sp.kronecker_product(off,m*off+n*P), J*sp.kronecker_product(D,W))
    delta = 1-r
    internal = sp.Matrix([[-n*A.det(),delta,0],[delta,beta*gamma*n,m],[0,m,n]])
    equal(internal.det(),n*(A.det()*(m**2-beta*gamma*n**2)-delta**2))
    # KJ is the native upper-right odd block, and its inverse has this factor.
    full_k = sp.diag(K,K)
    equal((full_k*J).inv()*J, full_k/r)
    equal(J*full_k*J, r*full_k.inv())


def nilpotents():
    r, m, f, g, s, a, b, c, d = sp.symbols("r m f g s a b c d")
    K = sp.diag(1,r)
    W = sp.Matrix([[m,g],[-f,-m]])
    X = sp.Matrix([[a,b],[c,-a]])
    for N,expected in [(sp.Matrix([[0,1],[0,0]]),[-r*c,(1+r)*a-m,0,c+f]),
                       (sp.Matrix([[0,0],[1,0]]),[r*(b-g),0,r*m-(1+r)*a,-b])]:
        equal((X-W)*K*N-N*K*X,sp.Matrix(2,2,expected))
    N = sp.Matrix([[-s,1],[-s**2,s]])
    intertwiner = (X-W)*K*N-N*K*X
    special = intertwiner.subs(r,-1)
    equal(special[0,1],s*g-m)
    equal(special[1,0],s*(s*m-f))
    substitutions = {a:-s*b+(s*g*r+m)/(r+1), c:-s**2*b+s**2*g+s*m/r,
                     f:-s**2*g-s*m*(r**2+1)/r}
    pivots = [intertwiner[i,j] for i,j in ((0,0),(0,1),(1,1))]
    assert sp.factor(sp.Matrix(pivots).jacobian([a,c,f]).det()) != 0
    equal(intertwiner.subs(substitutions), sp.zeros(2))
    diag = ((X-W)*K*X+d*N*K*N-r*K).subs(substitutions)
    equal(sp.diff(diag[0,1],d),s*(r-1))
    solved = -diag[0,1].subs(d,0)/(s*(r-1))
    equal(diag[0,0].subs(d,solved),
          (-r*(m**2-f*g+(1+r)**2)/(1+r)**2).subs(substitutions))


def scalar_equations():
    k,r,a,b,c,m = sp.symbols("k r a b c m",nonzero=True)
    delta = 1-r
    # Polynomial elimination without cancelling either exceptional denominator.
    fg = -(1-k/r)*(1-r*k)*(r/k-a**2)
    quartic = (1-k)**4+(k*m*delta/r)**2
    equal((fg-m**2-delta**2).subs(m,(1-k)*a)*(-k/r)*(1-k)**2,
          quartic.subs(m,(1-k)*a))
    X = sp.Matrix([[a,b],[c,-a]])
    K = sp.diag(1,r)
    H = k*K.inv()*X.T
    equal(H.det().subs(b*c,r/k-a**2),-k)
    equal(H.trace(), -k*a*delta/r)
    equal(quartic.subs(k,r),delta**2*(delta**2+m**2))
    equal(quartic.subs(k,1/r),delta**2*(delta**2+m**2)/r**4)
    equal((1-k)**2-k*delta**2/r,(k-r)*(k-1/r))
    equal(-EPS*(k*K*X*K.inv())*EPS.inv()*K.inv(),H)


if __name__ == "__main__":
    native()
    nilpotents()
    scalar_equations()
    print("PASS: native curvature, intertwiner elimination, exceptional ratios and quartic")
