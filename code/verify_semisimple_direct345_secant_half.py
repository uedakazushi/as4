"""Koszul filtration for the whole kappa=-1/2 line of the invertible secant pencil."""
from functools import lru_cache

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from verify_semisimple_direct345_secant_axis import relations
from verify_semisimple_direct345_tangent_open import lower, t

d = sp.sqrt(2)
field = sp.QQ.algebraic_field(d)
a = d*(1+t*t)
excluded = sp.expand((1+t*t)*(4*(1+t*t)**2-1)*(2*(1+t*t)**2-1))
rel = relations(-sp.Rational(1,2), a, 0)
T = sp.eye(4)
zero = sp.zeros(0,4)


def regular_rep(matrix):
    """Multiplication on the rational basis 1,d; rank bounds work over either root."""
    conjugate = matrix.xreplace({d:-d})
    m0 = ((matrix+conjugate)/2).applyfunc(sp.expand)
    m1 = ((matrix-conjugate)/(2*d)).applyfunc(sp.expand)
    return m0.row_join(2*m1).col_join(m1.row_join(m0))


def upper(matrix, rank):
    actual = DomainMatrix.from_Matrix(matrix).convert_to(field.poly_ring(t)).rank()
    assert actual <= rank, (matrix.shape, rank, actual)


def exact_rank(matrix, rank):
    upper(matrix, rank)
    lower(regular_rep(matrix), 2*rank, excluded)


def mul(left, right):
    if not left.rows or not right.rows:
        return sp.zeros(0,6)
    return (sp.kronecker_product(left,right)*rel).applyfunc(sp.expand)


@lru_cache(None)
def hilbert(space):
    w = sp.Matrix(space)
    if not w.rows:
        return (0,0,0,0,0)
    n = w.rows
    assert n in (1,2)
    exact_rank(w,n)
    right = mul(w,T)
    left = sp.Matrix.hstack(*(mul(T,w[i,:]) for i in range(n)))
    r,l = (3,3) if n==1 else (5,4)
    exact_rank(right,r)
    exact_rank(left,l)
    return (0,n,r,l,1)


def step(w,p,c):
    wh,ph,ch = [hilbert(sp.ImmutableMatrix(m)) for m in (w,p,c)]
    assert wh[1] == ph[1]+1
    upper(w.col_join(p),wh[1])
    upper(mul(p,T).col_join(mul(w,c)),ph[2])
    assert tuple(x-y for x,y in zip((1,4,6,4,1),ch)) == tuple(
        x-y for x,y in zip(wh[1:],ph[1:]))+(0,)


def verify():
    X,Y,Z,W = [T[i,:] for i in range(4)]
    for p,c in ((X,W),(W,Y),(Y,Z),(Z,X)):
        step(p,zero,c)
    h = t*t+1
    p0 = sp.Matrix([[1,0,t,d*t]])
    p1 = sp.Matrix([[t,-d*t,-d*t*t,-2*h]])
    p2 = sp.Matrix([[0,1,-d*t/2,-t]])
    p3 = sp.Matrix([[t,d*t,d*h,2*t*t]])
    for p,c in ((p0,p1),(p1,p2),(p2,p3),(p3,p0.subs(t,-t))):
        step(p,zero,c)
    z = sp.Matrix([[0,0,1,d]])
    A,B = X.col_join(z),Y.col_join(z)
    D = sp.Matrix([[1,-d,0,0],[0,0,t*t,d*h]])
    F = sp.Matrix([[1,d,0,0],[0,0,h,d*t*t]])
    U = sp.Matrix([[t,0,-h,d*h],[0,1,d*t/2,t]])
    V = sp.Matrix([[1,0,t,d*t],[0,t,-d*h/2,h]])
    # For d'=-d the new square is t'^2=-t^2-2. Only the square occurs in D,F.
    def other(m):
        return m.applyfunc(lambda x: sp.expand(x.xreplace({d:-d}).subs(t**2,-t*t-2)))
    for w,p,c in ((A,X,D),(B,Y,F),(D,p1,U),(U,p2.subs(t,-t),other(F)),
                  (F,p3,V),(V,p0,other(D))):
        step(w,p,c)
    # W E1 and E1 W' are the same hyperplane of E2. A common nonzero
    # annihilating relation has matrix rank exactly two, as checked below.
    for w,c in ((D,other(B)),(F,other(A)),(A,other(D)),(B,other(F))):
        right = mul(w,T)
        upper(right.col_join(mul(T,c)),5)
        # Primitive coefficients of the unique annihilating relation.
        dm = DomainMatrix.from_Matrix(right).convert_to(field.poly_ring(t))
        vector = dm.nullspace().to_Matrix().T
        common = sp.gcd_list(list(vector), extension=d)
        vector = vector.applyfunc(lambda x:sp.cancel(x/common,extension=d))
        bilinear = (rel*vector).reshape(4,4).applyfunc(sp.expand)
        exact_rank(bilinear,2)
    print("PASS secant kappa=-1/2: point and plane colons and right kernels for a*(a^2-1)*(2*a^2-1) != 0")


if __name__ == "__main__":
    verify()
