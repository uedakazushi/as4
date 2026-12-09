"""Regularity and graded isomorphisms on both opposite-ratio zero-self planes."""
from itertools import product
import sympy as sp

from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_zero_self import base,first,form
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,beta,c,d,gamma,l,m,native_tensor,p,t,
)
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,product_rows,rank,nullspace
from verify_scalar_minus_zero_rank_five_three_generic_regular import check_rank

X,B,h = sp.symbols("X B h")
I = sp.I
field = GaussianMultivariateFunctionField(X,h)
fractions = sp.QQ_I.frac_field(X,h)


def tensor(time,axis,offset):
    # axis = (t/2)(p-a), offset = a+p-t.
    av = (offset+time+time*axis/2)/2
    pv = (offset+time-time*axis/2)/2
    values = {**base,t:time,a:av,p:pv,m:pv-time/2,beta:axis+2,gamma:axis-2,
              c:0,d:time,l:pv-time}
    values.update({key:expr.subs(R,-1).subs(values,simultaneous=True)
                   for key,expr in first.items()})
    return native_tensor(form,axis+2,axis-2,-1,values).applyfunc(sp.expand)


def exchange(W,permutation,scale,odd_sign):
    indices = [4*permutation[i]+permutation[j] for i,j in product(range(4),repeat=2)]
    diag = sp.diag(*[scale[i]*scale[j] for i,j in product(range(4),repeat=2)])
    return diag*W.extract(indices,indices)*diag/(odd_sign*sp.prod(scale))


def check():
    W = tensor(2*I,B,X)
    assert (exchange(W,[1,0,2,3],[-1,-1,-1,1],-1)-tensor(-2*I,B,X)).applyfunc(sp.expand).is_zero_matrix
    assert (exchange(W,[0,1,3,2],[-1,1,1,1],1)-tensor(2*I,-B,-X)).applyfunc(sp.expand).is_zero_matrix
    one,zero = field.one,field.zero
    H,offset,J = [field.from_sympy(expr) for expr in (h,X,I)]
    axis = 4/(one-H**2)-2
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    columns = sp.Matrix.hstack(*[(W[:,4*i+j]+W[:,4*j+i])/2 for i,j in pairs])
    def evaluate(expr):
        return sum((field.from_sympy(co)*axis**j*offset**k
                    for (j,k),co in sp.Poly(expr,B,X,domain=sp.QQ_I).terms()),zero)
    C = [[evaluate(e) for e in row] for row in columns.tolist()]
    x,y,P,Q = [[one if i==j else zero for i in range(4)] for j in range(4)]
    z,other = [zero,zero,H,one],[zero,zero,-H,one]
    w1 = [-one-J,zero,-one,one]
    w2 = [(-one+J)/(H+1),(one+J)/(H-1),one,zero]
    planes = [(x,y),(P,Q),(y,w1),(z,w2)]
    matrices = []
    for point,partner in [(x,x),(y,y),(z,other),(other,z)]:
        left = product_rows(C,point)
        assert all(not dot(partner,col) for col in zip(*left))
        matrices.extend([left,product_rows(C,point,False)])
    for first_vector,second_vector in planes:
        matrices.append(product_rows(C,first_vector)+product_rows(C,second_vector))
    for source,extra,plane in [(x,y,planes[2]),(y,w1,planes[1]),(z,P,planes[3]),(z,w2,planes[0])]:
        rows = product_rows(C,extra)
        assert rank(product_rows(C,source)+[[dot(v,col) for col in zip(*rows)] for v in plane],field)==3
    generators = [[zero]*16 for _ in range(2)]
    for idx,val in [(8,(1+J)/2),(9,(1-J)/2),(12,-(1+J)/2),(13,(1-J)/2)]:
        generators[0][idx] = val
    for idx,val in [(2,(1-J)/2),(3,(-1+J)/2),(6,(1+J)/2),(7,(1+J)/2)]:
        generators[1][idx] = val
    for mat,expected in zip(matrices[8:10],generators):
        kernel, = nullspace(mat,field)
        assert [dot(row,kernel) for row in C]==expected
    witnesses = ["123,012"]*2+["023,012"]*2+["012,012 012,013"]*4
    witnesses += ["12346,01234","01234,01234","02345,01234","01267,01234 01267,01235"]
    def parts(value):
        fraction = field.to_fraction_field(fractions,value)
        return fraction.numer.as_expr(),fraction.denom.as_expr()
    for j,(M,indices) in enumerate(zip(matrices,witnesses)):
        check_rank(M,3 if j<8 else 5,indices,[X,h-1,h+1],coefficients=field,
                   parts=parts,variables=(X,h),domain=sp.QQ_I)


if __name__=="__main__":
    check()
    print("PASS: both opposite-ratio planes are regular exactly off X=0; all exchanges verified")
