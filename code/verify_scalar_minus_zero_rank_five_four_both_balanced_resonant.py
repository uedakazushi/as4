"""Exclude both balanced square resonances away from primitive fourth-root ratios."""
import sympy as sp

from exact_multivariate_hilbert import FractionField,hilbert
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_both_balanced_regular import table
from verify_scalar_minus_zero_rank_five_four_both_balanced_squares import K,eta,q,scaled_residual,time_squared
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular

rate = (R-1)*K/(k-1)
keys = (a,b,c,g,i,l,m,p)
n = d-sp.Rational(1,2)
h = k-1
v0 = (R**2-1)*h**2/(8*K)
slope = (R**2-1)*K/2
offset = (R+1)*h/(2*(R-1)*K)
scaled = {
    a:1/K,c:1/K,l:1/K,b:k/K+offset-n,m:1/K-offset-n,
    g:k**2/K+v0+R*h*n-slope*n**2,p:1/K+v0-R*h*n-slope*n**2,
    i:k/K+(3*R**2+1)*h**2/(8*K)+slope*n**2,
}


def recover():
    assert sp.factor(time_squared.subs(q,2/K)-rate**2)==0
    assert sp.factor((eta*K).subs(q,2/K)-(R**2*h**2+K**2)/2)==0
    rr = scaled_residual(rate**2).subs(q,2/K).applyfunc(sp.factor)
    assert rr.subs(scaled,simultaneous=True).applyfunc(sp.factor).is_zero_matrix
    factors = [R,R-1,R**2+1,k,k-1,k+1]
    allowed = {sp.Poly(w,R,k).monic().as_expr() for w in factors}
    for w in [*scaled.values(),*rr]:
        assert all(sp.Poly(fac,R,k).monic().as_expr() in allowed for fac,_ in sp.factor_list(sp.denom(sp.factor(w)))[1])
    nums = [sp.Poly(sp.fraction(w)[0],*keys,d).as_expr() for w in rr if w]
    targets = [sp.expand(sp.fraction(sp.factor(key-scaled[key]))[0]) for key in keys]
    src = 'ring S=(0,R,k),(a,b,c,g,i,l,m,p,d),lp;option(redSB);\n'
    src += "ideal J="+",".join(encode(w) for w in nums)+";\n"
    src += "ideal F="+",".join(encode(w) for w in targets)+";\n"
    src += '''matrix M=lift(J,F);if(size(ideal(matrix(J)*M-matrix(F)))){ERROR("resonance lift");}
int j,h;poly w;number den;ring B=0,(R,k),dp;int z;poly D;
'''
    src += "ideal units="+",".join(encode(w) for w in factors)+";setring S;\n"
    src += '''for(j=1;j<=nrows(M);j++){for(h=1;h<=ncols(M);h++){w=M[j,h];while(w!=0){
        den=denominator(leadcoef(w));setring B;D=imap(S,den);
        for(z=1;z<=size(units);z++){while(reduce(D,std(ideal(units[z])))==0){D=D/units[z];}}
        if(deg(D)>0){ERROR("missing special parameter");}
        setring S;w=w-lead(w);
    }}}
'''
    run_singular(src,"VERIFIED ALL RESONANT COEFFICIENTS")


def exclude(sign):
    time = sign*rate
    vals = {R:R,f:1,k:k,o:1,r:1,t:time,u:K/time,beta:2*time**2/K**2,
            gamma:time**2*(R**2*h**2+K**2)/(2*K**2),d:time*d}
    vals.update({key:time*w for key,w in scaled.items()})
    field = FractionField([R,k,d])
    cols = table(vals,field)
    relations = [[(j//4,j%4,cols[j][n]) for j in range(16) if cols[j][n]] for n in range(6)]
    assert hilbert(relations,field,4)[0]==[1,4,10,20,37]


if __name__=="__main__":
    recover()
    for sign in (1,-1):
        exclude(sign)
    print("PASS: every noncritical balanced square resonance fails the degree-four Hilbert bound")
