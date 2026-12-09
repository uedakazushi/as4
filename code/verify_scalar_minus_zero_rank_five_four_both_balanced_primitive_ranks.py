"""All specializations of the twelve multiplication maps on the primitive chart."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma,native_tensor
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal_ranks import minor_prelude,verify_minors
from verify_scalar_minus_zero_rank_five_four_both_balanced_pole_ranks import R,Y,Z,block,product_matrices
from verify_scalar_minus_zero_rank_five_four_both_balanced_primitive import H,K0,U,coefficients,h0,v,vectors
from verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive import off


def setup():
    vals = coefficients(U)
    W = native_tensor(off,beta,gamma,R,{key:key for key in vals})
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    cols = sp.Matrix.hstack(*[W[:,4*i+j]+W[:,4*j+i] for i,j in pairs])
    unit = 2*U*(H**2+1)**2*h0**2*K0
    divisors = [unit*v,unit,unit*v**2,unit*v,v*(H**2+1)**3*h0**3,H*v*(H**2+1)*h0]
    cols = sp.Matrix(16,6,lambda i,j:sp.factor(cols[i,j].xreplace(vals))*divisors[j])
    # The polynomial encoding uses three fixed names for all exact rank checks.
    def put(name,matrix):
        return block(name,matrix.xreplace({v:R,H:Y,U:Z}))
    src = 'ring S=(0,jj),(R,Y,Z),dp;minpoly=jj^2+1;LIB "elim.lib";\n'+put("CC",cols)
    scales = [1]*6+[(H+1)*(H**2+1)*h0,v*(H**2+1)*h0]
    for name,pt,scale in zip(("xpt","ypt","fpt","qpt","zpt","ppt","exta","extb"),vectors(),scales):
        src += put(name,scale*sp.Matrix([pt]))
    return src+product_matrices()+'''
poly fx=(Y-jj)*Z+Y+jj;poly fy=(Y+jj)*Z+Y-jj;
poly fp=((R-1)*(Y^2-1)+2*(R+1)*Y)*Z+(R-1)*(Y^2+1);
poly fm=(R+1)*(Y^2+1)*Z+(R+1)*(Y^2-1)-2*(R-1)*Y;
ideal units=R,R-1,R+1,R+jj,R-jj,Y,Y-1,Y+1,Y+jj,Y-jj,Z,
           (R+1)*Y-R+1,(R-1)*Y+R+1,fx,fy,fp,fm;
'''+minor_prelude()


if __name__=="__main__":
    witness = ["123,015"]*2+["023,235"]*2+["012,014 012,024"]*4+[
        "12346,01245 12346,01345","01234,01245 01235,01245 01234,01345",
        "02345,01234 02345,01245","01267,01234"]
    verify_minors(setup(),witness,"VERIFIED ALL ORDINARY PRIMITIVE RANKS")
    print("PASS: all twelve ranks at every primitive ordinary parameter away from the four growth graphs")
