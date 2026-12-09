"""Fourth-root eigenratio, characteristic-zero degree five, and the Jordan square obstruction."""
import sympy as sp

from exact_gaussian_hilbert import GaussianField
from exact_multivariate_hilbert import hilbert
from verify_scalar_minus_zero_rank_five_complement_pure import J

r = sp.I
D = sp.diag(1, -1)
off = sp.Matrix([[0, 1], [1, 0]])
identity = sp.eye(2)


def mixed_graph(X, Y, Z, m):
    correction = m*sp.kronecker_product(D, D)
    M = sp.Matrix(4, 4, lambda v, w: ((X,Y),(Z,-X))[v%2][w%2][v//2,w//2])
    K = sp.diag(1, r, 1, r)
    assert ((M-correction)*(J.inv()*K*J).inv()*M-K).applyfunc(sp.expand).is_zero_matrix
    return (J*(M-correction)*(K*J).inv()).applyfunc(sp.expand)


def boundary():
    a, beta = sp.symbols("a beta")
    m = 1-r
    X = sp.Matrix([[a, 1], [(1-a)*(a+r), -a]])
    coupled = (X, ((1+r)*X-m*D)/(2*r), ((1-r)*X-m*D)/r)
    for triple, variables in [(coupled, [a, beta]), ((D, sp.zeros(2), off), [beta]),
                              ((-r*D, off, sp.zeros(2)), [beta])]:
        G = mixed_graph(*triple, m)
        C = sp.zeros(16, 6)
        for pos, (v, w) in enumerate([(0, 2), (0, 3), (1, 2), (1, 3)]):
            for col in range(4):
                C[4*v+w,col] = int(pos==col)+G[pos,col]
                C[4*w+v,col] = int(pos==col)-G[pos,col]
        C[11,4] = C[14,4] = 1
        C[1,5], C[10,5], C[15,5] = 2, 1, beta
        field = GaussianField(variables)
        rels = [[(v//4, v%4, field.from_sympy(C[v,col])) for v in range(16) if C[v,col]]
                for col in range(6)]
        assert hilbert(rels, field, 5)[0] == [1, 4, 10, 20, 35, 57]


def jordan_column():
    a,b,c,n = sp.symbols("a b c n")
    A = sp.Matrix([[a,b],[b,c]])
    V = sp.Matrix(2,2,sp.symbols("v:4"))
    def symmetric(i,j,k,l):
        if max(i,j,k,l) < 2:
            return n*A[i,j]*A[k,l]
        if max(i,j)<2:
            k,l=sorted((k,l))
            return A[i,j]*V[k,l-2]
        i,j=sorted((i,j))
        return V[i,j-2]*A[k,l]
    assert symmetric(0,1,1,0)-symmetric(0,0,1,1) == -n*a*c+n*b*b
    curvature = sp.Matrix(2,2, lambda i,j:symmetric(i,1,j+2,0)-symmetric(i,0,j+2,1))
    assert curvature == A*sp.Matrix([[0,-1],[1,0]])*V


if __name__ == "__main__":
    boundary()
    jordan_column()
    print("PASS: three generic fifth-degree obstructions and the native Jordan square criterion")
