"""All primitive internal parameters away from the two primitive eigenvalue ratios."""
import sympy as sp
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from verify_scalar_minus_zero_rank_five_complement_flags import C,E,h,s0,v
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,native_tensor,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular
from verify_scalar_minus_zero_rank_five_four_zero_opposite import exchange
from verify_scalar_minus_zero_rank_five_three_generic_growth import dot,nullspace,product_rows,rank
from verify_scalar_minus_zero_rank_five_three_generic_regular import check_rank

off = sp.Matrix([[0,1],[1,0]])
Z = sp.Symbol("Z")
I = sp.I
coefficients = (a,b,c,d,g,i,l,m,p)


def support(ratio,lam):
    return {f:1,k:-1,o:1,r:1,t:0,u:-lam*(ratio+1)/ratio,
            beta:(1-ratio)/(ratio+1),gamma:ratio**2*(1-ratio)/(ratio+1)}


def tensor(ratio,parameter):
    pv = (ratio+ratio**2*parameter)/(ratio+1)
    gv = (ratio-ratio**2/parameter)/(ratio+1)
    normalized = {a:(gv+ratio**2-ratio)/ratio**2,b:gv/ratio-1,c:(ratio-1)/ratio,
                  d:0,g:gv,i:ratio**2-ratio,l:(pv+ratio**2-ratio)/ratio**2,
                  m:1-pv/ratio,p:pv}
    values = {**support(ratio,I),**{key:I*w for key,w in normalized.items()}}
    return native_tensor(off,values[beta],values[gamma],ratio,values)


def primitive_residual(ratio):
    sub = {**support(ratio,I),R:ratio}
    ev = lambda mat:mat.subs(sub,simultaneous=True).applyfunc(sp.cancel)
    ee,cc,col,vv = ev(E),ev(C),ev(h.col_join(sp.Matrix([s0]))),ev(v)
    S = I*sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]])
    A = (S-vv*vv.T/sub[u]).row_join(col[:4,:]).col_join(col.T)
    return ((A-cc)*ee.inv()*A-ee.T).applyfunc(lambda w:sp.cancel(w,extension=I))


def recover():
    residual = primitive_residual(R)
    pv = (R+R**2*Z)/(R+1)
    gv = (R-R**2/Z)/(R+1)
    vals = {a:(gv+R**2-R)/R**2,b:gv/R-1,c:(R-1)/R,d:0,g:gv,i:R**2-R,
            l:(pv+R**2-R)/R**2,m:1-pv/R,p:pv}
    assert residual.subs(vals,simultaneous=True).applyfunc(sp.cancel).is_zero_matrix
    equations = [sp.fraction(w)[0] for w in residual if w]
    def rational_part(expr):
        real,imag = sp.expand(expr).as_independent(I,as_Add=True)
        assert real==0 or imag==0
        return real if imag==0 else sp.cancel(imag/I)
    source = 'ring S=0,(a,b,c,d,g,i,l,m,p,R),lp;LIB "elim.lib";option(redSB);\n'
    source += "ideal J="+",".join(encode(rational_part(w)) for w in equations)+";\n"
    source += "ideal H=std(sat(J,ideal(R*(R^2-1)*(R^2+1)))[1]);\n"
    expected = [R**2*a-g-R**2+R,R*b-g+R,R*c-R+1,d,i-R**2+R,
                R**2*l-p-R**2+R,R*m+p-R,((R+1)*g-R)*((R+1)*p-R)+R**4]
    for expr in expected:
        source += f'if(reduce({encode(expr)},H)!=0){{ERROR("coefficient recovery");}}\n'
    run_singular(source,"VERIFIED HYPERBOLA")


def verify():
    recover()
    W = tensor(R,Z)
    assert (exchange(W,[1,0,2,3],[-1,-1,-1,1],-1)-tensor(R,-1/Z)).applyfunc(sp.cancel).is_zero_matrix
    assert (exchange(W,[0,1,3,2],[R,-R,1,1],-R)-tensor(1/R,Z)).applyfunc(sp.cancel).is_zero_matrix
    field = GaussianMultivariateFunctionField(R,Z)
    ff = sp.QQ_I.frac_field(R,Z)
    one,zero = field.one,field.zero
    ratio,zeta,J = map(field.from_sympy,(R,Z,I))
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    table = sp.Matrix.hstack(*[(W[:,4*j+h]+W[:,4*h+j])/2 for j,h in pairs])
    table = [[field.from_sympy(sp.cancel(w)) for w in row] for row in table.tolist()]
    x,y,P,Q = [[one if i==j else zero for i in range(4)] for j in range(4)]
    z,other = [zero,zero,ratio,one],[zero,zero,-ratio,one]
    w1 = [ratio*(ratio-1),zero,J*ratio*(ratio+J),ratio-J]
    w2 = [(one-J)*(ratio-1)/(2*(ratio+1)),-(one+J)/2,one,zero]
    planes = [(x,y),(P,Q),(y,w1),(z,w2)]
    matrices = []
    for pt,partner in [(x,x),(y,y),(z,other),(other,z)]:
        left = product_rows(table,pt)
        assert all(not dot(partner,col) for col in zip(*left))
        matrices.extend([left,product_rows(table,pt,False)])
    for first,last in planes:
        matrices.append(product_rows(table,first)+product_rows(table,last))
    for src,extra,plane in [(x,y,planes[2]),(y,w1,planes[1]),(z,P,planes[3]),(z,w2,planes[0])]:
        rows = product_rows(table,extra)
        assert rank(product_rows(table,src)+[[dot(pt,col) for col in zip(*rows)] for pt in plane],field)==3
    for M,ids,block in [(matrices[8],(8,9,12,13),(one,J*zeta,ratio,-J*ratio*zeta)),
                        (matrices[9],(2,3,6,7),(one,ratio,-J*zeta,J*ratio*zeta))]:
        vec, = nullspace(M,field)
        actual = [dot(row,vec) for row in table]
        target = [zero]*16
        for index,w in zip(ids,block):
            target[index] = w
        assert actual[ids[0]] and actual==[actual[ids[0]]*w for w in target]
        assert block[0]*block[3]-block[1]*block[2] in (2*J*ratio*zeta,-2*J*ratio*zeta)
    choices = ["123,012"]*2+["023,012 023,013"]*2+["012,012 012,013"]*4
    choices += ["12346,01234 12346,01245","01234,01234 01234,01245 01235,01234 01235,01245 01245,01245",
                "02345,01234","01267,01234"]
    def parts(value):
        frac = field.to_fraction_field(ff,value)
        return frac.numer.as_expr(),frac.denom.as_expr()
    for j,(M,indices) in enumerate(zip(matrices,choices)):
        check_rank(M,3 if j<8 else 5,indices,[R,R-1,R+1,R-I,R+I,Z],
                   coefficients=field,parts=parts,variables=(R,Z),domain=sp.QQ_I)


if __name__=="__main__":
    verify()
    print("PASS: all noncritical primitive-internal hyperbolas and their graded isomorphisms")
