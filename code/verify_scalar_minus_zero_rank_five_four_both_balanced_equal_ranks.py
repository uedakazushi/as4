"""All closed points of both equal-mixed charts, using localized determinantal ideals."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma,native_tensor
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import (
    R,Y,coefficients,inputs,vectors,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_pole_ranks import Z,block,product_matrices
from verify_scalar_minus_zero_rank_five_four_negative_mixed_primitive import off
from verify_scalar_minus_zero_rank_five_four_zero_generic import run_singular


def setup(primitive):
    rr,_,ss = inputs(primitive)
    vals = coefficients(rr,ss,Z)
    W = native_tensor(off,beta,gamma,R,{key:key for key in vals})
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    cols = sp.Matrix.hstack(*[W[:,4*i+j]+W[:,4*j+i] for i,j in pairs])
    if primitive:
        divisors = [4*Y**2*Z]*4+[Y**3,Y]
        scalar1,scalar2 = Y,1
        units = "ideal units=Y,Y+1,Z,Z+1,(Y+2)*Z+Y;"
    else:
        v = Y**2-1
        divisors = [R**2*Z*(R+1)*v**2]*4+[R**3*v**3,R*(R-1)*(R**2+Y**2)*v]
        scalar1 = scalar2 = 2*R*v
        units = '''
poly fp=(R+Y)*(R^2+Y)*Z+R*(Y-1)*(R-Y);
poly fm=(R-Y)*(R^2-Y)*Z-R*(Y+1)*(R+Y);
ideal units=R,R-1,R+1,R+jj,R-jj,Y-1,Y+1,R+jj*Y,R-jj*Y,Z,Z+1,fp,fm;
'''
    # A polynomial conversion fails if any denominator survives these units.
    cols = sp.Matrix(16,6,lambda i,j:sp.factor(cols[i,j].xreplace(vals))*divisors[j])
    src = 'ring S=(0,jj),(R,Y,Z),dp;minpoly=jj^2+1;LIB "elim.lib";\n'+block("CC",cols)
    names = ("xpt","ypt","fpt","qpt","zpt","ppt","exta","extb")
    for name,v,scale in zip(names,vectors(primitive),[1]*6+[scalar1,scalar2]):
        src += block(name,scale*sp.Matrix([v]))
    return src+product_matrices()+units+minor_prelude()


def minor_prelude():
    return '''
proc stripUnits(poly p){
 if(p==0){return(0);}int z;
 for(z=1;z<=size(units);z++){while(reduce(p,std(ideal(units[z])))==0){p=p/units[z];}}
 return(p);
}
int u;ideal G;poly h;
'''


def verify(primitive):
    if primitive:
        witness = ["123,015"]*2+["023,235"]*2+[
            "012,014 012,024","012,014","012,014","012,014 012,024",
            "12346,01245 12346,01345","01234,01245 01235,01245 01234,01345",
            "02345,01234 02345,01245","01267,01234"]
    else:
        witness = ["123,015"]*2+["023,235"]*2+["012,012 012,013"]*4+[
            "12346,01234","01234,01245 01234,01234 01235,01234",
            "02345,01234 02345,01245","01267,01234 01267,01235"]
    verify_minors(setup(primitive),witness,"VERIFIED EQUAL MIXED RANKS")


def verify_minors(src,witness,marker):
    def entries(s):
        return "intvec("+",".join(str(int(v)+1) for v in s)+")"
    for j,items in enumerate(witness,1):
        src += "G=0;\n"
        for item in items.split():
            rows,cols = item.split(",")
            src += f"h=stripUnits(det(submat(M[{j}],{entries(rows)},{entries(cols)})));G=G,h;\n"
        src += '''G=std(G);for(u=1;u<=size(units);u++){if(G[1]!=1){G=std(sat(G,ideal(units[u]))[1]);}}
if(G[1]!=1){ERROR("uncovered equal-mixed rank boundary");}
'''
    run_singular(src,marker)


if __name__=="__main__":
    for primitive in (True,False):
        verify(primitive)
    print("PASS: twelve localized rank bounds in each chart, including the double zero-product line")
