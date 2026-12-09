"""All single-vanishing-square four-entry parameters at zero self-pairing."""
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_four_zero_cross import R,Z,filtration_matrices,tensor
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows
from verify_scalar_minus_zero_rank_five_three_generic_regular import check_rank

K = GaussianMultivariateFunctionField(R,Z)
fractions = sp.QQ_I.frac_field(R,Z)
one,zero = K.one,K.zero
ratio,zeta,J = [K.from_sympy(v) for v in (R,Z,sp.I)]
basis = [[one if i==j else zero for i in range(4)] for j in range(4)]


def columns(parameter):
    W = tensor(R,parameter,sp.I*(R-1)/R)
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    C = sp.Matrix.hstack(*[(W[:,4*i+j]+W[:,4*j+i])/2 for i,j in pairs])
    return [[K.from_sympy(sp.cancel(e)) for e in row] for row in C.tolist()]


def growth():
    C = columns(-sp.I*(R-1)/(R+1))
    P = basis[2]
    def transpose(matrix):
        return list(map(list,zip(*matrix)))
    outgoing = nullspace(transpose(product_rows(C,P)),K)
    incoming = nullspace(transpose(product_rows(C,P,False)),K)
    assert len(outgoing)==len(incoming)==2
    products = [[dot(last,col) for col in zip(*product_rows(C,first))]
                for first in outgoing for last in incoming]
    assert len(nullspace(transpose(products),K))==2


def regular():
    C = columns(Z)
    x,y,P,Q = basis
    w1 = [(ratio-1)*(ratio-J)/(2*ratio),zero,-one,one]
    w2 = [-(ratio-1)*(ratio+J)/(2*ratio),(ratio-1)*(ratio-J)/(2*ratio),zero,one]
    matrices = filtration_matrices(C,K,ratio,zeta,basis,P,P,Q,w1,w2)
    witnesses = ["123,012 123,013 123,014"]*2+["023,012 023,013 023,014"]*2
    witnesses += ["013,012 013,013"]*4
    witnesses += ["12346,01234 12346,01245","01345,01234 01345,01245 01457,01234",
                  "02345,01234 02345,01245","01367,01235 01467,01235"]
    allowed = [R,Z,R-1,R+1,R-sp.I,R+sp.I,(R+1)*Z+sp.I*(R-1)]
    def parts(value):
        frac = K.to_fraction_field(fractions,value)
        return frac.numer.as_expr(),frac.denom.as_expr()
    for j,(M,indices) in enumerate(zip(matrices,witnesses)):
        check_rank(M,3 if j<8 else 5,indices,allowed,coefficients=K,parts=parts,
                   variables=(R,Z),domain=sp.QQ_I)


if __name__=="__main__":
    growth()
    regular()
    print("PASS: exactly one exponentially growing point on each single-square section")
