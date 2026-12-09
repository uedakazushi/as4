"""Lower bounds on all twelve ranks over the projection pole chart (Singular 4)."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma,native_tensor
from verify_scalar_minus_zero_rank_five_four_both_balanced_poles import (
    I,R,Y,Z,delta,ell,mixed,numer,off,sqpar,v,vectors,
)
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular


def polynomial(expr):
    poly = sp.Poly(sp.cancel(expr),R,Y,Z,domain=sp.QQ_I)
    # Parentheses keep rational coefficients distinct from exponent notation.
    result = []
    for powers,coeff in poly.terms():
        term = ["("+encode(coeff).replace("I","jj")+")"]
        term.extend(f"{var}^{power}" for var,power in zip((R,Y,Z),powers) if power)
        result.append("*".join(term))
    return "+".join(result) or "0"


def block(name,mat):
    return f"matrix {name}[{mat.rows}][{mat.cols}]="+",".join(polynomial(w) for w in mat)+";\n"


def product_matrices():
    return '''
proc evalPoint(matrix vt,int left){
 matrix M[4][6];int a,b,c,n;
 for(a=1;a<=4;a++){for(b=1;b<=4;b++){
   if(left){n=4*(b-1)+a;}else{n=4*(a-1)+b;}
   for(c=1;c<=6;c++){M[a,c]=M[a,c]+vt[1,b]*CC[n,c];}
 }}
 return(M);
}
proc together(matrix M,matrix N){return(transpose(concat(transpose(M),transpose(N))));}
list M=evalPoint(xpt,1),evalPoint(xpt,0),evalPoint(ypt,1),evalPoint(ypt,0),
       evalPoint(zpt,1),evalPoint(zpt,0),evalPoint(ppt,1),evalPoint(ppt,0);
M[9]=together(M[1],M[3]);M[10]=together(evalPoint(fpt,1),evalPoint(qpt,1));
M[11]=together(M[3],evalPoint(exta,1));M[12]=together(M[5],evalPoint(extb,1));
'''


def setup():
    vals = sqpar()
    W = native_tensor(off,beta,gamma,R,{key:key for key in vals})
    pairs = [(0,2),(0,3),(1,2),(1,3),(2,3),(0,1)]
    native = sp.Matrix.hstack(*[W[:,4*j+h]+W[:,4*h+j] for j,h in pairs])
    divisors = [R*(R-1)*(R+1)**2*(Y**2-1)*v**2*numer,
                (R-1)*(R+1)**2*(Y**2-1)*v**2*delta,
                R*Z*(R+1)*v**2*numer**2,Z*(R+1)*v**2*numer*delta,
                v**3*numer,R*v*numer*delta]
    columns = sp.Matrix(16,6,lambda j,h:sp.factor(native[j,h].xreplace(vals))*divisors[h])
    source = 'ring S=(0,jj),(R,Y,Z),dp;minpoly=jj^2+1;LIB "elim.lib";\n'+block("CC",columns)
    scalars = (1,1,1,1,delta,delta,2*(R+I)*v*delta,2*mixed*v*ell*delta)
    for name,pt,weight in zip(("xpt","ypt","fpt","qpt","zpt","ppt","exta","extb"),vectors(),scalars):
        source += block(name,weight*sp.Matrix([pt]))
    return source+product_matrices()+'''
poly n=(R^2+1)*Y^2+R^2-3;poly delta=(3*R^2-1)*Y^2-R^2-1;
poly ell=(R-jj)*Y-jj*R+1;
poly fy=(R-1)*Z+R+1;
poly fp=(R^2-1)*(Y+1)^2+2*(R-Y)*(R*Y-1)*Z;
poly fm=(R^2-1)*(1-Y)^2-2*(R+Y)*(R*Y+1)*Z;
ideal units=R,R-1,R+1,R+jj,R-jj,Y-1,Y+1,R*Y-1,R*Y+1,n,delta,Z,ell,fy,fp,fm;
proc stripUnits(poly p){
 if(p==0){return(0);}int z;
 for(z=1;z<=size(units);z++){while(deg(units[z])>0 && reduce(p,std(ideal(units[z])))==0){p=p/units[z];}}
 return(p);
}
int u;ideal G;poly g;
'''


def verify():
    witnesses = (["123,012"]*2+["023,235"]*2+["012,012 012,013"]*4
                 +["12346,01234 12346,01245","01234,01245 01235,01234 01235,01245",
                   "02345,01234 02345,01245","01267,01234"])
    source = setup()
    for chart,entries in enumerate([*witnesses,"01267,01235"],1):
        j = min(chart,12)
        if chart==12:
            source += "ideal original=units;units=units,Y;\n"
        if chart==13:
            source += "M[12]=subst(M[12],Y,0);units=subst(original,Y,0);\n"
        source += "G=0;\n"
        for entry in entries.split():
            rows,cols = entry.split(",")
            def indices(s):
                return "intvec("+",".join(str(int(i)+1) for i in s)+")"
            source += f"g=stripUnits(det(submat(M[{j}],{indices(rows)},{indices(cols)})));G=G,g;\n"
        source += '''G=std(G);for(u=1;u<=size(units);u++){if(G[1]!=1){G=std(sat(G,ideal(units[u]))[1]);}}
if(G[1]!=1){ERROR("uncovered rank boundary");}
'''
    run_singular(source,"VERIFIED EVERY POLE RANK")


if __name__=="__main__":
    verify()
    print("PASS: twelve uniform rank bounds at every point outside the three projection pole divisors")
