"""Twelve uniform localized rank bounds on the single-square Laurent chart."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma,native_tensor
from verify_scalar_minus_zero_rank_five_four_both_balanced_conics import off
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal_ranks import minor_prelude,verify_minors
from verify_scalar_minus_zero_rank_five_four_both_balanced_pole_ranks import block,polynomial,product_matrices,Y,Z
from verify_scalar_minus_zero_rank_five_four_both_balanced_single_square import (
    I,R,U,V,coefficients,roots,vectors,
)


def setup():
    vals = coefficients(U)
    tensor = native_tensor(off,beta,gamma,R,{key:key for key in vals})
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    native = sp.Matrix.hstack(*[tensor[:,4*j+h]+tensor[:,4*h+j] for j,h in pairs])
    neg,pos = 2*R*V-V**2+1,2*R*V+V**2-1
    left,right = (R-1)*V-R-1,(R+1)*V-R+1
    common = 2*U*(R-1)*(R+1)**2*(V**2+1)**2
    scales = [common*neg*pos*left,common*(V**2+1)*neg*left,common*pos**2*right,
              common*(V**2+1)*pos*right,pos,(R-1)*neg*pos]
    cols = sp.Matrix(16,6,lambda row,h:sp.factor(native[row,h].xreplace(vals))*scales[h])
    def matrix(name,mat):
        return block(name,mat.xreplace({V:Y,U:Z}))
    src = 'ring S=(0,jj),(R,Y,Z),dp;minpoly=jj^2+1;LIB "elim.lib";\n'+matrix("CC",cols)
    for name,v,scalar in zip(("xpt","ypt","fpt","qpt","zpt","ppt","exta","extb"),vectors(),
                             [1]*6+[2*(V-I)**2,2*pos]):
        src += matrix(name,scalar*sp.Matrix([v]))
    factors = [(R**2-1)*V*(V**2+1)*U-(R-1)**2*V**2+(R+1)**2,
               (R**2-1)*(V**2+1)*U+(R+1)**2*V**3-(R-1)**2*V,
               (R**2-1)*(V**2+1)*U+R**2*(V-1)**2-(V+1)**2]
    for factor,root in zip(factors,roots):
        assert sp.factor(factor.subs(U,root))==0
    src += product_matrices()
    for name,factor in zip(("fx","fy","fq"),factors):
        src += f"poly {name}="+polynomial(factor.xreplace({V:Y,U:Z}))+";\n"
    return src+'''
ideal units=R,R-1,R+1,R-jj,R+jj,Y,Y-1,Y+1,Y-jj,Y+jj,Z,2*R*Y-Y^2+1,2*R*Y+Y^2-1,
 (R-1)*Y-R-1,(R-1)*Y+R+1,(R+1)*Y-R+1,(R+1)*Y+R-1,fx,fy,fq;
'''+minor_prelude()


def verify():
    witness = ["123,015"]*2+["023,235"]*2+["012,012 012,013"]*4+[
        "12346,01234 12346,01245 12346,01345",
        "01456,01245 01456,01345",
        "02345,01234 02345,01245","01267,01235"]
    verify_minors(setup(),witness,"VERIFIED SINGLE SQUARE RANKS")


if __name__=="__main__":
    verify()
    print("PASS: twelve lower bounds on the whole single-square chart with the three growth graphs removed")
