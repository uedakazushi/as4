"""Both signs of the internal/eigenvalue resonance and their reciprocal charts."""
import sympy as sp

from exact_multivariate_hilbert import FractionField,hilbert
from verify_scalar_minus_zero_rank_five_complement_flags import C,E,h,s0,v
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,native_tensor,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive import off
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular


def support(sign):
    return {f:1,k:-1,o:1,r:1,t:0,u:2*sign/(R-1),
            beta:(R-1)**2/2,gamma:R**2*(R-1)**2/2}


def coefficients(sign):
    iv = sign*((R+1)*d**2+(R-1)*(3*R**2-1)/4)
    base = sign*(R-1)/2
    return {a:base,b:-sign*R-d,c:base,g:sign*R**2*(R-1)-2*R*d-iv,i:iv,
            l:base,m:sign*R-d,p:sign*R**2*(R-1)+2*R*d-iv}


def verify_recovery(sign):
    values = support(sign)
    def ev(mat):
        return mat.subs(values,simultaneous=True).applyfunc(sp.cancel)
    ee,cc,col,vv = ev(E),ev(C),ev(h.col_join(sp.Matrix([s0]))),ev(v)
    S = sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]])
    A = (S-vv*vv.T/values[u]).row_join(col[:4,:]).col_join(col.T)
    residual = ((A-cc)*ee.inv()*A-ee.T).applyfunc(sp.factor)
    sol = coefficients(sign)
    assert residual.subs(sol,simultaneous=True).applyfunc(sp.cancel).is_zero_matrix
    equations = []
    for entry in residual:
        if entry:
            num,den = sp.fraction(entry)
            assert all(factor in (R,R-1,R+1) for factor,_ in sp.factor_list(den)[1])
            equations.append(encode(num))
    src = 'ring S=0,(a,b,c,g,i,l,m,p,d,R),dp;LIB "elim.lib";option(redSB);\n'
    src += "ideal J="+",".join(equations)+";\n"
    src += "ideal H=std(sat(J,ideal(R*(R^4-1)))[1]);\n"
    for key,value in sol.items():
        relation = encode(sp.expand(4*(key-value)))
        src += f'if(reduce({relation},H)!=0){{ERROR("resonant coefficient");}}\n'
    run_singular(src,"VERIFIED RESONANT RECOVERY")


def verify_hilbert(sign):
    values = {**support(sign),**coefficients(sign)}
    W = native_tensor(off,values[beta],values[gamma],R,values)
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    cols = sp.Matrix.hstack(*[(W[:,4*j+h]+W[:,4*h+j])/2 for j,h in pairs])
    field = FractionField([R,d])
    table = [[field.from_sympy(w) for w in row] for row in cols.tolist()]
    relations = [[(j//4,j%4,table[j][h]) for j in range(16) if table[j][h]] for h in range(6)]
    assert hilbert(relations,field,4)[0]==[1,4,10,20,37]


if __name__=="__main__":
    for sign in (1,-1):
        verify_recovery(sign)
        verify_hilbert(sign)
    print("PASS: both resonant parabolas and both reciprocal charts have no regular fibers")
