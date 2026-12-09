"""A two-plane Koszul filtration in the apolar algebra of a cyclic quartic."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_three_conic_boundary import (
    FractionField,check_dimension,relations,u,
)

identity = sp.eye(4)
x,y,p,q = identity.columnspace()
E,F = identity[:,:2],identity[:,2:]
s,g = sp.symbols("s g")


def fact(M):
    return M.applyfunc(lambda e: sp.factor(e,extension=sp.I) if e.has(sp.I) else sp.factor(e))


def rank(M):
    return fact(M).to_DM(extension=True).to_field().rank()


def kernel(M):
    K = fact(M).to_DM(extension=True).to_field().nullspace(divide_last=True)
    return fact(K.to_Matrix().T)


def left(C,v):
    return fact(sp.kronecker_product(v.T,identity)*C)


def right(C,v):
    return fact(sp.kronecker_product(identity,v.T)*C)


def plane(C,S):
    return sp.Matrix.vstack(*[left(C,S[:,j]) for j in range(S.cols)])


def same(A,B):
    assert rank(A.row_join(B))==rank(A)==rank(B)


def certificate(C,d,w1,w2,complement_pair=(p,q)):
    first,second = complement_pair
    z,other = first+d*second,first-d*second
    planes = [E,F,y.row_join(w1),z.row_join(w2)]
    points = [x,y,z,other]
    point_products = []
    for point,successor in zip(points,[x,y,other,z]):
        for A in (left(C,point),right(C,point)):
            assert rank(A)==3
            point_products.append(A)
        assert fact(successor.T*left(C,point)).is_zero_matrix
    plane_products = [plane(C,S) for S in planes]
    assert all(rank(A)==5 for A in plane_products)
    pure_blocks = []
    for A,opposite,rows,cols in [(plane_products[0],F,[2,3],[0,1]),
                                  (plane_products[1],E,[0,1],[2,3])]:
        T = fact(C*kernel(A)).reshape(4,4)
        assert rank(T)==2 and fact(T*opposite).is_zero_matrix
        pure_blocks.append(T.extract(rows,cols))
    for source,next_vector,target in [(x,y,planes[2]),(y,w1,F),
                                      (z,second,planes[3]),(z,w2,E)]:
        # Products next_vector * target are contained in source * D_1.
        A = left(C,source)
        assert rank(A.col_join(fact(target.T*left(C,next_vector))))==3
    return point_products,plane_products,pure_blocks


def unit(value):
    factors = [s,s-1,s+1,s**2-2*s-1,s**2+2*s-1,g,sp.expand(g*(s**2-1)**3-8*s**3)]
    num,den = sp.fraction(sp.factor(value))
    assert num!=0
    for part in (num,den):
        assert all(f in factors for f,_ in sp.factor_list(part)[1]),value


def prescribed_minor(A,rows,cols):
    B = A.extract(rows,cols).to_DM(extension=True).to_field()
    return sp.factor(B.domain.to_sympy(B.det()))


def minus_one():
    uu = (s-1/s)/4
    d = (s+1/s)/2
    C = relations(-sp.S.One,uu,-g,g,[s,g])
    w1 = x+p/2-(2*uu+1)*q/2
    w2 = 2*s*x/(s+1)+4*s*y/((s-1)**2*(s+1))+q
    points,planes,blocks = certificate(C,d,w1,w2)
    witnesses = [
        ((1,2,3),(0,1,2)),((1,2,3),(3,4,5)),
        ((0,2,3),(1,2,3)),((0,2,3),(0,1,5)),
        ((0,1,3),(0,3,5)),((0,1,3),(0,1,2)),
        ((0,1,3),(0,3,5)),((0,1,3),(0,1,2)),
        ((1,2,3,4,6),(0,1,2,3,5)),((0,1,3,4,5),(0,1,3,4,5)),
        ((0,2,3,4,5),(1,2,3,4,5)),((0,1,3,6,7),(0,1,2,3,5)),
    ]
    for A,(rows,cols) in zip(points+planes,witnesses,strict=True):
        unit(prescribed_minor(A,rows,cols))
    for T in blocks:
        for entry in T:
            unit(sp.fraction(sp.factor(entry))[1])
        unit(T.det())
    # The additional failure curve is tested with the original relation space.
    bad = 1/(8*u**3)
    check_dimension(relations(-sp.S.One,u,-bad,bad,[u]),FractionField([u]),5,60)


def nonresonant_example():
    ratio = sp.Integer(2)
    uu = sp.Rational(3,2)
    bb = -sp.Rational(55,63)
    gg = 3*bb
    H = ratio**2+1
    L = (ratio-1)**2*uu**2-1
    assert uu*(ratio**2-1)*(H**2*bb**2+4*L*gg**2)+H**3*bb+2*H**2*gg==0
    C = relations(ratio,uu,bb,gg,[])
    certificate(C,sp.S.One,-4*x+5*p+q,y)


if __name__=="__main__":
    minus_one()
    nonresonant_example()
    print("PASS: uniform exact AS regularity at ratio minus one and a nonresonant regular algebra")
