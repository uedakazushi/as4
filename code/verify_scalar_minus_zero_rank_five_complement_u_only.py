"""The two complementary-plane types with the extra symmetric form in U only."""
import sympy as sp

from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert
from verify_scalar_minus_zero_rank_five_complement_fourth import D, J, mixed_graph, off, r
from verify_scalar_minus_zero_rank_five_complement_pure import cross


def boundary():
    a, b, c, v1, v2 = sp.symbols("a b c v1 v2")
    DU = sp.kronecker_product(D, sp.eye(2))
    K = sp.diag(1, r, 1, r)
    inverse = (K*J).inv()
    m = 1-r
    X = sp.Matrix([[a, b],[c, -a]])
    Y, Z = ((1+r)*X-m*D)/(2*r), ((1-r)*X-m*D)/r
    def graph_raw(X, Y, Z):
        M = sp.Matrix(4,4,lambda v,w: ((X,Y),(Z,-X))[v%2][w%2][v//2,w//2])
        return (J*(M-m*sp.kronecker_product(D,D))*inverse).applyfunc(sp.expand)

    H = graph_raw(X,Y,Z)+DU
    assert (H[1,:]-(1-r)*H[0,:]/2).applyfunc(sp.expand).is_zero_matrix
    assert (H[3,:]-(1-r)*H[2,:]/2).applyfunc(sp.expand).is_zero_matrix
    for cols, var in [([0,1],b),([2,3],c)]:
        v = sp.cancel(H.extract([0,2],cols).det()/var)
        assert v.is_number and v != 0
    for av in (1,-r):
        assert H.subs({a:av,b:0,c:0}).rank()==2
    E = sp.Matrix([[0,b],[c,0]])
    for H0, rows, cols in [(graph_raw(D,sp.zeros(2),E)+DU,[0,2],[0,2]),
                           (graph_raw(-r*D,E,sp.zeros(2))+DU,[1,3],[1,3])]:
        assert all(H0[i,:].is_zero_matrix for i in set(range(4))-set(rows))
        check = sp.expand(H0.extract(rows,cols).det())
        assert check.is_number and check != 0

    normalized = {b:1,c:(1-a)*(a+r)}
    for triple, variables in [
        ((X.subs(normalized),Y.subs(normalized),Z.subs(normalized)), [a,v1,v2]),
        ((D,sp.zeros(2),off), [v1,v2]),
        ((-r*D,off,sp.zeros(2)), [v1,v2]),
    ]:
        G = mixed_graph(*triple,m)
        k1,k2 = (G+DU).nullspace()
        v = v1*k1+v2*k2
        d = DU*v
        n = sp.cancel(-(d.T*inverse*v)[0]/2)
        shift = d.T*inverse
        C = sp.zeros(16,6)
        for pos,(left,right) in enumerate(cross):
            for col in range(4):
                C[4*left+right,col] = int(pos==col)+G[pos,col]
                C[4*right+left,col] = int(pos==col)-G[pos,col]
            C[4*left+right,4], C[4*right+left,4] = d[pos], -d[pos]
        for col in range(4):
            C[1,col], C[4,col] = shift[col], -shift[col]
        C[1,4], C[4,4], C[11,4], C[14,4], C[1,5] = n, -n, m, m, 2
        field = GaussianField(variables)
        data = [[(w//4,w%4,field.from_sympy(C[w,col])) for w in range(16) if C[w,col]]
                for col in range(6)]
        assert hilbert(data,field,4)[0] == [1,4,10,20,37]


def schur():
    delta,m,n = sp.symbols("Delta m n")
    K = sp.diag(1,r,1,r)
    v = sp.Matrix(sp.symbols("v:4"))
    d = sp.kronecker_product(D,sp.eye(2))*v
    z = sp.Matrix([-m,delta])
    internal = sp.diag(n,n)
    mixed = sp.zeros(4,1).row_join(v).col_join(d.row_join(sp.zeros(4,1)))
    x = delta*(K*J).inv()*v
    assert mixed*z == (delta*v).col_join(-m*d)
    reduced = (z.T*internal*z-(-m*d).T*x)[0]
    assert sp.expand(reduced-(m*m+delta*delta)*n-m*delta*(d.T*(K*J).inv()*v)[0])==0


if __name__ == "__main__":
    schur()
    boundary()
    print("PASS: internal Schur equations, constant kernel ranks and three generic degree-four exclusions")
