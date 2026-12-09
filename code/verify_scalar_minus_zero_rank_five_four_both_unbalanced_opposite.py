"""No off-balance regular point at eigenvalue ratio -1, including k=1."""
import sympy as sp

from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_zero_rank_five_complement_flags import C,E,O,h as flag_column,off,s0,v as flag_mixed
from verify_scalar_minus_zero_rank_five_complement_rank_one import R,a,b,beta,c,d,f,g,gamma,i,k,l,m,o,p,r,t,u
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import check_growth
from verify_scalar_minus_zero_rank_five_four_both_balanced_regular import table
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular

X,Y,T,z = sp.symbols("X Y T z")
coords = (a,b,c,d,g,i,l,m,p,X,Y)
S = sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]])
mixed = sp.Matrix([1,k,1,1])
signed = sp.diag(1,1,-1,-1)*mixed
border = sp.Matrix([k*X,Y,X,Y])-T*mixed
corner = X*Y-T**2
square = (X*Y+2*(R-1)*(k*X-Y/R)-T**2)/(R-1)**2-(k+1)*T/R


def residual(w):
    N = S-mixed*mixed.T
    M = S-sp.kronecker_product(off,T*off+sp.diag(X,Y))
    top = M*O.inv()*N+signed*border.T/(1-R)-w*O.T
    right = M*O.inv()*border+signed*corner/(1-R)
    left = signed.T*O.inv()*N+border.T/(1-R)
    end = (signed.T*O.inv()*border)[0]+corner/(1-R)-w*(1-R)
    return top.row_join(right).col_join(left.row_join(sp.Matrix([[end]])))


def scaling():
    values = {k:k,o:1,r:1,f:1,t:T/u,beta:X/u**2,gamma:Y/u**2}
    vv = flag_mixed.xreplace(values)
    col = flag_column.col_join(sp.Matrix([s0])).xreplace(values)
    A = (S/u-vv*vv.T/u).row_join(col[:4,:]).col_join(col.T)
    original = (A-C.xreplace(values))*E.inv()*A-E.T
    scaled = residual(u**2)
    for j in range(5):
        for n in range(5):
            power = 3 if j<4 and n==4 else 1 if j==4 and n<4 else 2
            assert sp.factor(original[j,n]*u**power-scaled[j,n])==0
    assert sp.factor(residual(square)[4,4])==0


def lift_certificate(generators,targets,parameters,variables,units,order):
    def poly(expr):
        return encode(sp.expand(expr))
    src = f"ring S=(0,{','.join(map(str,parameters))}),({','.join(map(str,variables))}),{order};option(redSB);\n"
    src += "ideal raw="+",".join(poly(e) for e in generators)+";\n"
    src += "ideal target="+",".join(poly(e) for e in targets)+";\n"
    src += '''matrix cert=lift(raw,target);
if(size(ideal(matrix(raw)*cert-matrix(target)))){ERROR("incorrect lift");}
int j,n;poly h;number den;
'''
    src += f"ring U=0,({','.join(map(str,parameters))}),dp;ideal units="+",".join(poly(w) for w in units)+";\n"
    src += '''int v;poly D;setring S;
for(j=1;j<=nrows(cert);j++){for(n=1;n<=ncols(cert);n++){h=cert[j,n];while(h!=0){
 den=denominator(leadcoef(h));setring U;D=imap(S,den);
 for(v=1;v<=size(units);v++){while(reduce(D,std(ideal(units[v])))==0){D=D/units[v];}}
 if(deg(D)>0){ERROR("additional specialization required");}
 setring S;h=h-lead(h);
}}}
'''
    run_singular(src,"VERIFIED OPPOSITE LIFT")


def recover():
    def equations(change):
        # No symbolic denominator survives after fixing R=-1.
        rr = residual(square).subs({R:-1,**change},simultaneous=True).applyfunc(sp.factor)
        assert all(sp.denom(w).is_Integer for w in rr)
        return [sp.numer(w) for w in rr if w!=0]
    K = k+1
    for change,parameters,targets,units in [
        ({},(k,T),[1],[k,k-1,K,T,T-K,T-2*K,2*T-K]),
        ({T:K/2},(k,),[1],[k,k-1,K]),
        ({T:2*K},(k,),[X,Y],[k,k-1,K]),
    ]:
        lift_certificate(equations(change),targets,parameters,coords,units,"dp")
    # Localize at u^2 to remove the spurious zero-square component.
    equal = {k:1,R:-1}
    q0 = 4-T
    targets = [X-q0,Y-q0,*[4*w-q0 for w in (a,b,g,l,m,p)],c-i,
               2*d+2*i+T-8,16*i**2+(24*T-96)*i+5*T**2-48*T+112,2*(T-2)*z-1]
    lift_certificate([*equations({k:1}),z*square.xreplace(equal)-1],targets,(T,),
                     (z,a,b,c,d,g,i,l,m,p,Y,X),[T,T-2],"lp")


def growth():
    v = sp.Symbol("v")
    domain = FractionField([v])
    self_pair = v+1/v
    mixed_pair = 2+self_pair**2/2
    X0 = 4-mixed_pair
    iv = 3*X0/4+self_pair*(v-1/v)/4
    data = {**{key:X0/4 for key in (a,b,g,l,m,p)},c:iv,i:iv,d:(8-mixed_pair)/2-iv}
    sub = {R:-1,k:1,X:X0,Y:X0,T:mixed_pair,**data}
    assert residual(square).xreplace(sub).applyfunc(sp.factor).is_zero_matrix
    assert sp.factor(square.xreplace(sub)-self_pair**2)==0
    vals = {R:-1,k:1,f:1,o:1,r:1,t:mixed_pair/self_pair,u:self_pair,beta:X0/self_pair**2,gamma:X0/self_pair**2,
            **{key:w/self_pair for key,w in data.items()}}
    cols = table(vals,domain)
    one,zero = domain.one,domain.zero
    check_growth(domain,cols,[zero,zero,one,one],[zero,zero,-one,one])


if __name__=="__main__":
    scaling()
    recover()
    growth()
    print("PASS: every off-balance opposite-ratio regular candidate excluded at all mixed ratios")
