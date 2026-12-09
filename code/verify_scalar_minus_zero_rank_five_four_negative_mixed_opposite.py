"""Every four-entry zero-cross candidate at nonzero self and eigenvalue ratio -1."""
import sympy as sp
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_zero_rank_five_complement_flags import C,E,h,s0,v
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,check_dimension,d,f,g,gamma,i,k,l,m,native_columns,native_tensor,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular
from verify_scalar_minus_zero_rank_five_four_zero_opposite import exchange
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank
from verify_scalar_minus_zero_rank_five_three_generic_regular import check_rank

off = sp.Matrix([[0,1],[1,0]])
K = GaussianMultivariateFunctionField(u,m)
fractions = sp.QQ_I.frac_field(u,m)
U = K.from_sympy(u)
one,zero = K.one,K.zero


def coefficients(sign):
    pv = -sign+(1+sign*u)*m
    gv = 2/u-pv
    dv = sign*(1-m*u)
    return {f:1,k:-1,o:1,r:1,t:0,u:u,beta:2*sign/u,gamma:2*sign/u,
            a:gv-2*dv,b:dv-gv,c:sign,d:dv,g:gv,i:sign,l:sign+(1-sign*u)*m,m:m,p:pv}


def recover(sign,vals):
    support = {key:vals[key] for key in (f,k,o,r,t,u,beta,gamma)}
    support[R] = -1
    def ev(M):
        return M.subs(support,simultaneous=True).applyfunc(sp.factor)
    S = sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]])
    ee,cc,col,vv = ev(E),ev(C),ev(h.col_join(sp.Matrix([s0]))),ev(v)
    A = (S-vv*vv.T/u).row_join(col[:4,:]).col_join(col.T)
    residual = ((A-cc)*ee.inv()*A-ee.T).applyfunc(sp.factor)
    assert residual.subs(vals,simultaneous=True).applyfunc(sp.cancel).is_zero_matrix
    source = 'ring S=0,(a,b,c,d,g,i,l,p,m,u),lp; LIB "elim.lib";option(redSB);\n'
    source += "ideal J="+",".join(encode(sp.fraction(e)[0]) for e in residual if e)+";\n"
    source += "ideal G=std(sat(J,ideal(u))[1]);\n"
    for key in (a,b,c,d,g,i,l,p):
        equation = sp.cancel(u*(key-vals[key]))
        source += f'if(reduce({encode(equation)},G)!=0){{ERROR("missing coefficient");}}\n'
    run_singular(source,"VERIFIED RECOVERY")


def graded_dimensions(vals):
    for sub,param,expected in [({u:1},m,37),({u:-1},m,37),({m:1/u},u,40)]:
        values = {key:sp.sympify(value).subs(sub) for key,value in vals.items()}
        cols = native_columns(off,values[beta],values[gamma],-1,values,[param])
        check_dimension(cols,FractionField([param]),4,expected)


def positive(sign,vals):
    W = native_tensor(off,vals[beta],vals[gamma],-1,vals)
    row = exchange(W,[1,0,2,3],[-1,-1,-1,1],-1)
    column = exchange(W,[0,1,3,2],[-1,1,1,1],1)
    assert (row-W.subs(m,2/u-m)).applyfunc(sp.cancel).is_zero_matrix
    assert (column-W.subs({u:-u,m:-m},simultaneous=True)).applyfunc(sp.cancel).is_zero_matrix
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    C0 = sp.Matrix.hstack(*[(W[:,4*i+j]+W[:,4*j+i])/2 for i,j in pairs])
    table = [[K.from_sympy(sp.cancel(e)) for e in row] for row in C0.tolist()]
    x,y,P,Q = [[one if i==j else zero for i in range(4)] for j in range(4)]
    z,other = [zero,zero,one,one],[zero,zero,-one,one]
    if sign==1:
        w1,w2 = [zero,zero,-one,one],[-one,-one/U,one,zero]
        blocks = [[-(U-1)/2,-(U-1)/2,-(U+1)/2,(U+1)/2],[-2*one,2*one,2*one,2*one]]
        indices = ["123,012 123,023","123,012 123,014","023,012 023,023","023,012 023,014",
                   "012,012 012,024","012,012 012,023","012,012 012,014","012,012 012,023",
                   "12346,01234","01234,01245","02345,01234 02456,01234","01267,01234"]
    else:
        w1,w2 = [-2*one,zero,U-1,U+1],y
        blocks = [[2*one,-2*one,-2*one,-2*one],[(U+1)/2,(U-1)/2,(U+1)/2,-(U-1)/2]]
        indices = ["123,012 123,014","123,012 123,023","023,012 023,014","023,012 023,023",
                   "012,012 012,023","012,012 012,024","012,012 012,023","012,012 012,014",
                   "12346,01245","01234,01234","02345,01234","01267,01234 12467,01234"]
    planes = [(x,y),(P,Q),(y,w1),(z,w2)]
    matrices = []
    for pt,partner in [(x,x),(y,y),(z,other),(other,z)]:
        left = product_rows(table,pt)
        assert all(not dot(partner,col) for col in zip(*left))
        matrices.extend([left,product_rows(table,pt,False)])
    for pt,next_vec in planes:
        matrices.append(product_rows(table,pt)+product_rows(table,next_vec))
    for src,extra,plane in [(x,y,planes[2]),(y,w1,planes[1]),(z,P,planes[3]),(z,w2,planes[0])]:
        rows = product_rows(table,extra)
        assert rank(product_rows(table,src)+[[dot(vec,col) for col in zip(*rows)] for vec in plane],K)==3
    for j,(positions,block) in enumerate(zip([(8,9,12,13),(2,3,6,7)],blocks)):
        vector, = nullspace(matrices[8+j],K)
        target = [zero]*16
        for index,entry in zip(positions,block):
            target[index] = entry
        assert [dot(row,vector) for row in table]==target
        det = block[0]*block[3]-block[1]*block[2]
        assert det in (-(U*U-1)/2,-8*one)
    def parts(value):
        frac = K.to_fraction_field(fractions,value)
        return frac.numer.as_expr(),frac.denom.as_expr()
    for j,(M,witness) in enumerate(zip(matrices,indices)):
        check_rank(M,3 if j<8 else 5,witness,[u,u-1,u+1,m*u-1],coefficients=K,
                   parts=parts,variables=(u,m),domain=sp.QQ)


if __name__=="__main__":
    for sign in (1,-1):
        values = coefficients(sign)
        recover(sign,values)
        graded_dimensions(values)
        positive(sign,values)
    print("PASS: both negative-mixed opposite-ratio planes classified including all graded isomorphisms")
