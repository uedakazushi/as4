"""Recover every nonresonant conic, with specialization-safe coefficient lifts."""
import sympy as sp

from verify_scalar_minus_zero_rank_five_complement_flags import C,E,h,s0,v
from verify_scalar_minus_zero_rank_five_complement_rank_one import (
    R,a,b,beta,c,d,f,g,gamma,i,k,l,m,o,p,r,t,u,
)
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular

L,q = sp.symbols("L q")
A = R**2*((L*R)**2-1)
B = L**2-R**2
W = (L**2+1)*(R**2-1)
T,U,V = 2*A/(R*W),(L**2-1)*(R**2+1)/W,2*B/(R*W)
P0 = L*R*(L**2-1)*(R**2+1)/((L**2+1)*(R+1))
M0 = L*(L**2*R-L**2+2*R**2+R+1)/((L**2+1)*(R+1))
delta = L*(L**2+1)*R*(R-1)**2*(R+1)/2
l0 = L*(L**2-1)**2*(R**2+1)**2/(2*R*(L**2+1)*(R+1)*((L*R)**2-1))
sol = {m:M0-U*d+V*i,b:-M0-U*d-V*i,p:P0+T*d-U*i,g:P0-T*d-U*i,c:(B*i+delta)/A,
       l:l0+V*d-U*B*i/A,a:l0-V*d-U*B*i/A}
support = {f:1,k:-1,o:1,r:1,t:0,u:2*L*(R+1)/(R*(L**2-1)),
           beta:(R-1)*(L**2-1)/(2*(R+1)),gamma:R**2*(R-1)*(L**2-1)/(2*(R+1))}
conic = (A*d**2-B*i**2+L*R*(R-1)*(L**2-2*R**2-1)*i
         -R**2*(R-1)**2*((L**2-1)**2-4*L**2*R**2)/4)
im = R*(R-1)*(L**2-2*L*R-1)/(2*(L-R))
N = R**2*(L**2+1)*(R-1)
finite = {i:im+N/(B-A*q**2),d:N*q/(B-A*q**2)}
infinity = {i:im,d:sp.S.Zero}
bad_parameter = (L+1)*(L-R)/(R*(L-1)*(L*R+1))
base_units = [R,R-1,R+1,L,L-1,L+1,L**2+1,L-R,L+R,L*R-1,L*R+1]


def check_denominator(expr):
    den = sp.fraction(sp.factor(expr))[1]
    allowed = {sp.Poly(val,R,L).monic().as_expr() for val in base_units}
    assert all(sp.Poly(factor,R,L).monic().as_expr() in allowed
               for factor,_ in sp.factor_list(den)[1])


def recover():
    def ev(mat):
        return mat.subs(support,simultaneous=True).applyfunc(sp.factor)
    ee,cc,col,vv = ev(E),ev(C),ev(h.col_join(sp.Matrix([s0]))),ev(v)
    S = sp.Matrix([[a,b,c,d],[b,g,d,i],[c,d,l,m],[d,i,m,p]])
    top = (S-vv*vv.T/support[u]).row_join(col[:4,:]).col_join(col.T)
    residual = (top-cc)*ee.inv()*top-ee.T
    first = residual[:4,4]
    eliminated = (a,b,c,m)
    matrix = first.jacobian(eliminated)
    determinant = sp.factor(matrix.det(method="domain-ge"))
    check_denominator(1/determinant)
    right = -first.xreplace(dict.fromkeys(eliminated,sp.S.Zero))
    solved = dict(zip(eliminated,(matrix.inv()*right).applyfunc(sp.factor)))
    eqs = [sp.factor(w.subs(solved,simultaneous=True)) for w in residual]
    for w in [*eqs,*solved.values(),*sol.values(),1/A,1/B]:
        check_denominator(w)
    keep = (d,i,g,l,p)
    # Use distributed polynomial form to keep the generated lift deterministic.
    nums = [sp.Poly(sp.fraction(e)[0],*keep).as_expr() for e in eqs if e!=0]
    targets = [g-sol[g],p-sol[p],l-sol[l],conic]
    src = 'ring S=(0,R,L),(g,p,l,d,i),dp;option(redSB);short=0;\n'
    src += "ideal J="+",".join(encode(w) for w in nums)+";\n"
    src += "ideal F="+",".join(encode(sp.expand(sp.fraction(sp.factor(w))[0])) for w in targets)+";\n"
    src += '''matrix M=lift(J,F);
if(size(ideal(matrix(J)*M-matrix(F)))){ERROR("coefficient identity");}
int j,k;poly v;number den;
for(j=1;j<=nrows(M);j++){for(k=1;k<=ncols(M);k++){
    v=M[j,k];
    while(v!=0){
        den=denominator(leadcoef(v)*(R*(R+1)*L*(L^2-1))^8);
        if(den!=1 && den!=2 && den!=4){ERROR("unverified specialization");}
        v=v-lead(v);
    }
}}
'''
    run_singular(src,"VERIFIED NONRESONANT COEFFICIENT LIFTS")
    rest = {key:sol[key] for key in (g,p,l)}
    for key,w in solved.items():
        assert sp.factor(w.subs(rest,simultaneous=True)-sol[key])==0
    # d^2 is the leading term. Its coefficient A is a unit throughout the base.
    conic_poly = sp.Poly(conic,d,domain=sp.QQ.frac_field(R,L,i))
    for w in nums:
        value = w.subs(rest,simultaneous=True)
        assert sp.Poly(value,d,domain=conic_poly.domain).rem(conic_poly).is_zero


def check_chart():
    assert sp.factor(conic-(A*d**2-B*(i-im)**2+N*(i-im)))==0
    assert sp.factor(conic.subs(finite,simultaneous=True))==0
    assert sp.factor((d/(i-im)).subs(finite,simultaneous=True)-q)==0
    assert sp.factor(conic.subs(infinity,simultaneous=True))==0
    for val in (bad_parameter,1/bad_parameter,1/(B-A*bad_parameter**2)):
        check_denominator(val)


if __name__=="__main__":
    recover()
    check_chart()
    print("PASS: every nonresonant flattening and both charts of each smooth conic")
