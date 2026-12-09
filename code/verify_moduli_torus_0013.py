"""Sign branches and quantum specializations for the weights (0,0,1,3)."""
import sympy as sp

from verify_moduli_cy_external_components import check_tangent


a,b,c,s,h,k = sp.symbols("a b c s h k", nonzero=True)


def relations(e, f):
    matrix = sp.zeros(16,6)
    for j,(x,y,v,z,t) in enumerate([
            (0,0,1,1,1), (2,0,a,0,2), (2,1,e*a,1,2),
            (3,0,b,0,3), (3,1,f*b,1,3), (3,2,c,2,3)]):
        matrix[4*x+y,j],matrix[4*z+t,j] = 1,-v
    return matrix


def topped(e, f):
    # Cubic relation tensor of the first extension, then twisted rotations.
    Q = {(0,0):1,(1,1):-1}
    n3 = (-a,-e*a,1/a**2)
    n4 = (-a*b,-e*f*a*b,c/a**2,1/(c*b**2))
    def cycle(top, eigs, sign, length):
        result = {}
        for word,value in top.items():
            word = tuple(word)
            for _ in range(length):
                result[word] = result.get(word,0)+value
                value *= sign*eigs[word[-1]]
                word = (word[-1],)+word[:-1]
        return result
    cubic = cycle({(2,)+word:value for word,value in Q.items()},n3,1,3)
    quartic = cycle({(3,)+word:value for word,value in cubic.items()},n4,-1,4)
    flat = sp.zeros(16)
    for (i,j,k,l),value in quartic.items():
        flat[4*i+j,4*k+l] = value
        assert sp.cancel(quartic[l,i,j,k]+n4[l]*value) == 0
    R = relations(e,f)
    # A constant identity submatrix of the relation basis gives all columns.
    pivots = [0,8,9,12,13,14]
    assert R[pivots,:] == sp.eye(6)
    assert (flat-R*flat[pivots,:]).applyfunc(sp.cancel).is_zero_matrix
    assert flat.subs({a:2,b:3,c:5}).rank() == 6
    return n4


def degenerations():
    # Basis x,z+s^{-1}x diagonalizes both matrices and the generic quantum relation.
    G = sp.Matrix([[1,1/s],[0,1]])
    def shear(sc,u):
        M = sp.simplify(G*sp.diag(sc,sc*(1+s*u))*G.inv())
        assert M.subs(s,0) == sc*sp.Matrix([[1,u],[0,1]])
        return M
    A,B = shear(a,h),shear(b,k)
    assert (A*B-B*A).applyfunc(sp.cancel).is_zero_matrix
    for q0 in (1,1+s):
        standard = sp.Matrix([0,-q0,1,0])
        polynomial = (sp.kronecker_product(G,G)*standard).applyfunc(sp.cancel)
        expected = sp.Matrix([0 if q0==1 else -1,-q0,1,0])
        assert polynomial == expected


if __name__ == "__main__":
    degenerations()
    for e,f in [(-1,1),(-1,-1)]:
        n4 = topped(e,f)
        assert sp.cancel(sp.prod(n4)) == e*f
        check_tangent("exchange signs "+str((e,f)), relations(e,f),
                      {a:2,b:3,c:5}, (44,44,13,3,16), field=sp.QQ)
    print("PASS quantum and Jordan limits; both true top tensors.")
