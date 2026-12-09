"""The two equal-square sections and both fourth-root eigenvalue ratios."""
import sympy as sp
from verify_scalar_minus_zero_rank_five_four_zero_square import (
    K,R,Z,J,basis,fractions,one,ratio as parameter,zero,zeta,
)
from verify_scalar_minus_zero_rank_five_four_zero_cross import filtration_matrices,tensor
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,product_rows,nullspace
from verify_scalar_minus_zero_rank_five_three_generic_regular import check_rank


def columns(rr,zv,time):
    W = tensor(rr,zv,time)
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    table = sp.Matrix.hstack(*[(W[:,4*i+j]+W[:,4*j+i])/2 for i,j in pairs])
    return [[K.from_sympy(sp.cancel(e)) for e in row] for row in table.tolist()]


def growth(sign):
    C = columns(sp.I,sp.I*R if sign==1 else -sp.I/R,(sp.I-1)*R)
    pt,other = [zero,zero,sign*J,one],[zero,zero,-sign*J,one]
    def tr(matrix):
        return list(map(list,zip(*matrix)))
    outgoing = nullspace(tr(product_rows(C,pt)),K)
    incoming = nullspace(tr(product_rows(C,pt,False)),K)
    assert len(outgoing)==len(incoming)==2
    pairs = [[dot(last,col) for col in zip(*product_rows(C,first))]
             for first in outgoing for last in incoming]
    block, = nullspace(tr(pairs),K)
    assert block[0]*block[3]-block[1]*block[2]
    for left,right in [(pt,other),(other,pt)]:
        assert all(not dot(right,col) for col in zip(*product_rows(C,left)))


def regular(fourth_root):
    x,y,P,Q = basis
    if fourth_root:
        rr,h = J,J
        C = columns(sp.I,Z,(sp.I-1)*R)
        w1 = [(J-1)*(1-parameter)/2,zero,-one,one]
        w2 = [J*(parameter+1)/2,(parameter-1)/2,one,zero]
        allowed = [R-1,R+1,Z,R+sp.I*Z,R*Z+sp.I]
        witnesses = ["123,012 123,013"]*2+["023,012 023,013"]*2
        witnesses += ["012,014 012,024"]*4
        witnesses += ["12346,01245 12346,01345","01234,01245 01234,01345 01235,01245 01235,01345",
                      "02345,01234","01267,01234 01467,01234"]
    else:
        rr,h = parameter,one
        C = columns(R,Z,R-1)
        w1 = [zero,zero,-one,one]
        w2 = [(rr-1)/2,-(rr**2+1)/(2*(rr+1)),one,zero]
        allowed = [R,R-1,R+1,Z,R-sp.I,R+sp.I]
        witnesses = ["123,012 123,013","123,012","023,012","023,012 023,013"]
        witnesses += ["012,012 012,023","012,012","012,012","012,012 012,013"]
        witnesses += ["12346,01234 12346,01245","01234,01234 01234,01245","02345,01234","01267,01234"]
    z,other = [zero,zero,h,one],[zero,zero,-h,one]
    matrices = filtration_matrices(C,K,rr,zeta,basis,z,other,P,w1,w2)
    def parts(value):
        f = K.to_fraction_field(fractions,value)
        return f.numer.as_expr(),f.denom.as_expr()
    for j,(M,indices) in enumerate(zip(matrices,witnesses)):
        check_rank(M,3 if j<8 else 5,indices,allowed,coefficients=K,parts=parts,
                   variables=(R,Z),domain=sp.QQ_I)


if __name__=="__main__":
    for sign in (1,-1):
        growth(sign)
    regular(True)
    regular(False)
    print("PASS: both equal-square sections and the complete primitive fourth-root locus")
