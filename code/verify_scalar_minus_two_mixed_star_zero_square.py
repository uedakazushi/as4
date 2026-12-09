"""The rank-six locus and the obstructed boundary of the rank-three mixed star."""
import sympy as sp


def main():
    B = sp.Matrix([[sp.Symbol("u"),sp.Symbol("v"),sp.Symbol("p")],
                   [sp.Symbol("v"),sp.Symbol("w"),sp.Symbol("r")],
                   [sp.Symbol("p"),sp.Symbol("r"),sp.Symbol("s")]])
    D = sp.Matrix(3,3,lambda i,j:sp.Symbol("d"+str(min(i,j))+str(max(i,j))))
    b = sp.Matrix([0,0,1])
    pairs = [(1,2),(2,0),(0,1)]
    L = sp.Matrix(3,3,lambda i,a:b[pairs[a][1]]*B[i,pairs[a][0]]-b[pairs[a][0]]*B[i,pairs[a][1]])
    assert L*b==sp.zeros(3,1)
    assert (sp.eye(3)+L).det()==(sp.eye(3)-L).det()==1+B[:2,:2].det()
    assert (L*B+B*L.T).is_zero_matrix
    J = D.row_join(sp.eye(3)).col_join(sp.eye(3).row_join(sp.zeros(3)))
    cross = b.row_join(sp.zeros(3)).col_join(sp.zeros(3,1).row_join(L.T))
    last = sp.zeros(1,1).row_join(sp.zeros(1,3)).col_join(sp.zeros(3,1).row_join(D))
    expect = sp.zeros(1,1).row_join(sp.zeros(1,3)).col_join(sp.zeros(3,1).row_join(D+L*D*L.T))
    assert (last-cross.T*J.inv()*cross-expect).applyfunc(sp.expand).is_zero_matrix

    singular = {B[0,0]:0,B[1,1]:0,B[0,1]:1,B[0,2]:0,B[1,2]:0}
    at = L.subs(singular)
    assert at==sp.diag(1,-1,0)
    ker = sp.linsolve(list(D+at*D*at.T),sorted(D.free_symbols,key=str))
    assert ker==sp.FiniteSet((0,D[0,1],0,0,0,0))
    print("PASS mixed-star Schur complement, two Cayley determinants and the full resonant boundary")


if __name__=="__main__":
    main()
