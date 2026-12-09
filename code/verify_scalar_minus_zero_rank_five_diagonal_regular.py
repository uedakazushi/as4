"""All closed coefficients on the diagonal two-entry fourth-root conics."""
from functools import lru_cache
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_diagonal import diagonal_coefficients,off
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    a,c,check_dimension,gamma,native_columns,native_tensor,u,
)
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank
from verify_scalar_minus_zero_rank_five_three_generic_regular import check_rank,strip_units

s,v = sp.symbols("s v")
K = GaussianMultivariateFunctionField(s,v)
rational = sp.QQ_I.frac_field(s,v)
S,V = [K.from_sympy(w) for w in (s,v)]
I = K.from_sympy(sp.I)
one,zero = K.one,K.zero
uu = (S+one/S)/(2*(one-I))
eta = (S-one/S)/2
d = eta/uu**2
x,y,p,q = [[one if i==j else zero for j in range(4)] for i in range(4)]
z,other = [zero,zero,d,one],[zero,zero,-d,one]


@lru_cache(maxsize=1)
def source_terms():
    values = diagonal_coefficients(sp.I,u,a,c)
    W = native_tensor(off,1,values[gamma],sp.I,values)
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    table = sp.Matrix.hstack(*[(W[:,4*i+j]+W[:,4*j+i])/2 for i,j in pairs])
    return [[tuple(sp.Poly(part,u,a,c,domain=sp.QQ_I).terms()
                   for part in sp.fraction(sp.cancel(table[i,j],extension=sp.I)))
             for j in range(6)] for i in range(16)]


def coefficients(value):
    if value is None:
        av,cv = zero,(one-I)*uu/2
    else:
        av = -uu**3*(one+I*value)/(value**2-eta**2)
        cv = (one+I)*uu/2+value*av/uu**2
    assert not ((2+4*I*uu**2)*av**2+2*uu**4*cv**2+2*uu**3*av-2*uu**5*cv+uu**6)

    @lru_cache(maxsize=None)
    def monomial(m):
        return uu**m[0]*av**m[1]*cv**m[2]

    def evaluate(terms):
        return sum((K.from_sympy(b)*monomial(m) for m,b in terms),zero)

    return [[evaluate(num)/evaluate(den) for num,den in row] for row in source_terms()]


def bad_growth():
    constant = (one-I)*(S*S-1)/2
    parameters = [I,zero,-constant/(S*S+(one+I)*S-1),-constant/(S*S-(one+I)*S-1)]
    for j,(value,point) in enumerate(zip(parameters,[x,y,z,other])):
        C = coefficients(value)
        outgoing = nullspace(list(map(list,zip(*product_rows(C,point)))),K)
        incoming = nullspace(list(map(list,zip(*product_rows(C,point,False)))),K)
        assert len(outgoing)==len(incoming)==2
        pairs = [[dot(last,col) for col in zip(*product_rows(C,first))]
                 for first in outgoing for last in incoming]
        blocks = nullspace(list(map(list,zip(*pairs))),K)
        if j<2:
            assert len(blocks)>=2
        else:
            vec, = blocks
            assert vec[0]*vec[3]-vec[1]*vec[2]
            partner = other if j==2 else z
            for first,last in [(point,partner),(partner,point)]:
                assert all(not dot(last,col) for col in zip(*product_rows(C,first)))


def vertical():
    for sign in (1,-1):
        base = sign*(1+sp.I)/2
        av = -base**3*(1+sp.I*v)/v**2
        cv = (1+sp.I)*base/2+v*av/base**2
        values = diagonal_coefficients(sp.I,base,av,cv)
        points = native_columns(off,1,0,sp.I,values,[v])
        check_dimension(points,GaussianMultivariateFunctionField(v),4,37)


def split(value):
    f = K.to_fraction_field(rational,value)
    return f.numer.as_expr(),f.denom.as_expr()


def positive(infinity):
    C = coefficients(None if infinity else V)
    assert rank(C,K)==6
    w1 = [-8*(one+I)*S**2*(S+1)**2/(S**2+1)**3,zero,
          4*I*S*(S+1)**2/(S**2+1)**2,one]
    w2 = [(one-I)*S*(S-1)**2/(S**2+1),(one+I)*(S**2+1)/(4*S),S-1,zero]
    planes = [(x,y),(p,q),(y,w1),(z,w2)]
    matrices = []
    for pt,partner in [(x,x),(y,y),(z,other),(other,z)]:
        left = product_rows(C,pt)
        assert all(not dot(partner,col) for col in zip(*left))
        matrices.extend([left,product_rows(C,pt,False)])
    for first,second in planes:
        matrices.append(product_rows(C,first)+product_rows(C,second))
    for source,next_point,space in [(x,y,planes[2]),(y,w1,planes[1]),
                                    (z,p,planes[3]),(z,w2,planes[0])]:
        extra = [[dot(row,col) for col in zip(*product_rows(C,next_point))] for row in space]
        assert rank(product_rows(C,source)+extra,K)==3

    plus = s*s+(1+sp.I)*s-1
    minus = s*s-(1+sp.I)*s-1
    constant = (1-sp.I)*(s*s-1)/2
    factors = [s,s-1,s+1,s-sp.I,s+sp.I]
    factors += ([plus,minus] if infinity else
                [v,v-sp.I,2*s*v-s*s+1,2*s*v+s*s-1,plus*v+constant,minus*v+constant])
    allowed = [sp.Poly(f,s,v,domain=sp.QQ_I).monic().as_expr() for f in factors]
    for matrix,support in zip(matrices[8:10],[(8,9,12,13),(2,3,6,7)]):
        vec, = nullspace(matrix,K)
        tensor = [dot(row,vec) for row in C]
        assert all(not t for j,t in enumerate(tensor) if j not in support)
        fractions = [split(tensor[i]) for i in support]
        denom = sp.lcm([b for a,b in fractions],s,v,extension=sp.I)
        entries = [sp.cancel(a*denom/b,extension=sp.I) for a,b in fractions]
        common = sp.gcd_list(entries,s,v,extension=sp.I)
        a,b,c,e = [sp.cancel(entry/common,extension=sp.I) for entry in entries]
        det = sp.expand(a*e-b*c)
        assert det!=0 and strip_units(det,allowed,(s,v),sp.QQ_I)==1
    indices = INFINITY if infinity else FINITE
    for j,(matrix,witness) in enumerate(zip(matrices,indices.splitlines(),strict=True)):
        check_rank(matrix,3 if j<8 else 5,witness,allowed,
                   coefficients=K,parts=split,variables=(s,v),domain=sp.QQ_I)


FINITE = """123,012 123,013
123,012 123,013
023,012 023,013
023,012 023,013
012,024
012,024
012,024
012,024
12346,01245 12346,01345
01234,01245 01234,01345 01235,01245
02345,01234
01267,01234"""

INFINITY = """123,012
123,012
023,012
023,012
012,014
012,014
012,014
012,014
12346,01245
01234,01245 01235,01245
02345,01234
01267,01234"""


if __name__=="__main__":
    bad_growth()
    vertical()
    positive(False)
    positive(True)
    print("PASS: exact regular locus of every diagonal two-entry conic")
