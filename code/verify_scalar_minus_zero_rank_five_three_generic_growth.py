"""Four forbidden sections of the nonexceptional three-entry conic."""
from functools import lru_cache
from itertools import product

import sympy as sp

from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import R,b,beta,g,gamma,native_tensor,u
from verify_scalar_minus_zero_rank_five_complement_three_conic_boundary import coefficient_values

r,h,v = sp.symbols("r h v")
field = FractionField([r,h,v])
one,zero = field.one,field.zero
ratio,sheet,parameter = [field.from_sympy(s) for s in (r,h,v)]
H = ratio*ratio+1
U = ratio*(sheet-one/sheet)/2
self_pair = U/(ratio-1)
d = ratio*(sheet+one/sheet)/H
basis = [[one if i==j else zero for i in range(4)] for j in range(4)]
x,y,p,q = basis
z = [zero,zero,one,d]
other = [zero,zero,one,-d]


@lru_cache(maxsize=1)
def coefficient_columns():
    values = coefficient_values(R,u,b,g)
    W = native_tensor(sp.Matrix([[0,1],[1,0]]),values[beta],values[gamma],R,values)
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    table = sp.Matrix.hstack(*[(W[:,4*i+j]+W[:,4*j+i])/2 for i,j in pairs])
    return [[tuple(sp.Poly(part,R,u,b,g).terms() for part in sp.fraction(sp.factor(table[i,j])))
             for j in range(6)] for i in range(16)]


def columns(parameter_value):
    if parameter_value is None:  # The point at infinity in the parameter line.
        B,G = -one,zero
    else:
        v0 = parameter_value
        G = v0/(2*v0-U*(v0*v0+1))
        B = (U*v0-1)*G
    assert not (B*B+B+(U*U-1)*G*G+G)
    bb = H*B/(self_pair*(ratio*ratio-1))
    gg = H*H*G/(2*self_pair*(ratio*ratio-1))
    substitutions = [ratio,self_pair,bb,gg]

    @lru_cache(maxsize=None)
    def monomial(exponents):
        term = one
        for value,power in zip(substitutions,exponents):
            for _ in range(power):
                term = term*value
        return term

    def evaluate(terms):
        return sum((monomial(degrees)*field.from_sympy(c) for degrees,c in terms),zero)

    return [[evaluate(num)/evaluate(den) for num,den in row] for row in coefficient_columns()]


def dot(a,b):
    return sum((c*e for c,e in zip(a,b) if c and e),a[0]-a[0])


def nullspace(rows,coefficients=field):
    """Return a right kernel basis, as row vectors over the native function field."""
    A = [row[:] for row in rows]
    width = len(A[0])
    pivots = []
    for col in range(width):
        current = len(pivots)
        source = next((i for i in range(current,len(A)) if A[i][col]),None)
        if source is None:
            continue
        A[current],A[source] = A[source],A[current]
        scale = A[current][col]
        A[current] = [entry/scale for entry in A[current]]
        for i in range(len(A)):
            if i!=current and A[i][col]:
                factor = A[i][col]
                A[i] = [a-factor*b for a,b in zip(A[i],A[current])]
        pivots.append(col)
    vectors = []
    for col in range(width):
        if col not in pivots:
            vec = [coefficients.zero]*width
            vec[col] = coefficients.one
            for row,pivot in enumerate(pivots):
                vec[pivot] = -A[row][col]
            vectors.append(vec)
    return vectors


def rank(rows,coefficients=field):
    return len(rows[0])-len(nullspace(rows,coefficients))


def product_rows(C,a,left=True):
    return [[sum((a[j]*C[4*j+i if left else 4*i+j][k] for j in range(4) if a[j]),a[0]-a[0])
             for k in range(6)] for i in range(4)]


def forbidden_parameters():
    return [
        zero,
        (ratio+1)*(ratio+1)/(2*ratio*U),
        sheet*(ratio+1)*(sheet-1)/(ratio*(sheet*sheet*sheet+1)+sheet*(sheet+1)),
        sheet*(ratio+1)*(sheet+1)/(ratio*(sheet*sheet*sheet-1)-sheet*(sheet-1)),
    ]


def growth():
    for j,(value,point) in enumerate(zip(forbidden_parameters(),[x,y,z,other])):
        C = columns(value)
        assert rank(C)==6
        outgoing = nullspace(list(map(list,zip(*product_rows(C,point)))))
        incoming = nullspace(list(map(list,zip(*product_rows(C,point,False)))))
        assert len(outgoing)==len(incoming)==2
        pairs = [[dot(last,col) for col in zip(*product_rows(C,first))]
                 for first,last in product(outgoing,incoming)]
        blocks = nullspace(list(map(list,zip(*pairs))))
        if j<2:
            assert len(blocks)>=2
        else:
            assert len(blocks)==1
            a,b,c,e = blocks[0]
            assert a*e-b*c
            partner = other if j==2 else z
            for first,last in [(point,partner),(partner,point)]:
                assert all(not dot(last,col) for col in zip(*product_rows(C,first)))


if __name__=="__main__":
    growth()
    print("PASS: independent concatenations force exponential growth on all four sections")
