"""The finite flat cubic of the off-balance k=1 branch has exponential growth everywhere."""
import sympy as sp

from exact_multivariate_hilbert import FractionField
from verify_scalar_minus_zero_rank_five_complement_rank_one import beta,gamma
from verify_scalar_minus_zero_rank_five_four_both_balanced_equal import check_growth
from verify_scalar_minus_zero_rank_five_four_both_balanced_regular import table
from verify_scalar_minus_zero_rank_five_four_both_unbalanced_opposite import (
    R,T,X,Y,a,b,c,d,f,g,i,k,l,m,o,p,r,residual,square,t,u,z,
)
from verify_scalar_minus_zero_rank_five_four_zero_generic import encode,run_singular

ordered = (z,a,b,c,d,g,i,l,m,p,Y,X)
leading = (X**2,X*Y,Y**2,p,m,l,i,g,d,c,b,a,z)


def flat_cubic():
    eq = residual(square).subs(k,1)
    polys = []
    for expression in [*eq,z*square.subs(k,1)-1]:
        n,den = sp.fraction(sp.factor(expression))
        assert all(q in (R,R-1) for q,_ in sp.factor_list(den)[1])
        if n!=0:
            polys.append(encode(sp.expand(n)))
    src = "ring S=(0,R,T),("+",".join(map(str,ordered))+"),(lp(10),dp(2));option(redSB);short=0;\n"
    src += "ideal raw="+",".join(polys)+";\nideal expected="+",".join(encode(w) for w in leading)+";\n"
    src += '''ideal G=std(raw);int n,h;poly entry;number baseDen;
if(size(G)!=size(expected)){ERROR("unexpected graph size");}
for(n=1;n<=size(G);n++){
 G[n]=G[n]/leadcoef(G[n]);
 if(lead(G[n])!=expected[n]){ERROR("unexpected leading monomial");}
 print("BASIS="+string(G[n]));
}
matrix cert=lift(raw,G);if(size(ideal(matrix(raw)*cert-matrix(G)))){ERROR("failed localized inclusion");}
ideal pieces=G,ideal(cert);
ring U=0,(R,T),dp;ideal units=R,R-1,R+1,T,T-2;poly D;int j;setring S;
for(n=1;n<=size(pieces);n++){entry=pieces[n];while(entry!=0){
 baseDen=denominator(leadcoef(entry));setring U;D=imap(S,baseDen);
 for(j=1;j<=size(units);j++){while(reduce(D,std(ideal(units[j])))==0){D=D/units[j];}}
 if(deg(D)>0){ERROR("new vertical divisor");}setring S;entry=entry-lead(entry);
}}
'''
    stdout = run_singular(src,"VERIFIED FLAT CUBIC")
    symbols = {str(v):v for v in (*ordered,R,T)}
    basis = [sp.sympify(row[6:].replace("^","**"),locals=symbols)
             for row in stdout.splitlines() if row.startswith("BASIS=")]
    assert len(basis)==len(leading)
    tails = [sp.cancel(lm-poly) for lm,poly in zip(leading,basis)]
    assert all(set(sp.Poly(w,*ordered).monoms()) <= {
        (0,)*12,(0,)*10+(1,0),(0,)*11+(1,)} for w in tails)
    # Multiplication by X in the basis 1,X,Y after a good rational specialization.
    columns = [sp.Poly(w.xreplace({R:2,T:3}),X,Y) for w in (X,tails[0],tails[1])]
    mat = sp.Matrix([[col.coeff_monomial(mon) for col in columns] for mon in (1,X,Y)])
    D = sp.Symbol("D")
    polynomial = sp.Poly(mat.charpoly(D).as_expr(),D)
    assert sp.expand(256*polynomial.as_expr()-(256*D**3-2528*D**2+7180*D-5547))==0
    assert sp.Poly(256*polynomial.as_expr(),D,modulus=5).is_irreducible
    return tails[:3],dict(zip(leading[3:],tails[3:]))


def generic_growth(tails,graph):
    V = sp.Symbol("V")
    L = (R+1)**2*V**2
    A = (R+1)*(R-3)*V**2-1
    B = (R+1)*(3*R-1)*V**2+1
    C,D = L+2*R+1,R*L+R+2
    rr = (R-1)**2*V**2
    ratio = R*A*D/(B*C)
    temp = 2*rr*(L**2+6*L+1)/(A*B)
    xx = -2*rr*C**2/(R**2*A**2)
    yy = -2*rr*D**2/B**2
    self_pair = -2*V*(R-1)*(R+1)*(1+rr)*(1+L)/(R*A*B)
    sub = {T:sp.factor(temp),X:sp.factor(xx),Y:sp.factor(yy)}
    assert sp.factor(temp.diff(V))!=0
    assert sp.factor(yy-ratio**2*xx)==0
    assert sp.factor(square.subs(k,1).xreplace(sub)-self_pair**2)==0
    assert sp.factor(self_pair.subs(V,-V)+self_pair)==0
    for lm,w in zip(leading[:3],tails):
        assert sp.factor((lm-w).xreplace(sub))==0
    data = {key:sp.factor(value.xreplace(sub)) for key,value in graph.items()}
    assert sp.factor(data[z]*self_pair**2-1)==0
    vals = {R:R,k:1,f:1,o:1,r:1,t:sp.factor(temp/self_pair),u:sp.factor(self_pair),
            beta:sp.factor(xx/self_pair**2),gamma:sp.factor(yy/self_pair**2),
            **{key:sp.factor(w/self_pair) for key,w in data.items() if key!=z}}
    domain = FractionField([R,V])
    cols = table(vals,domain)
    root = domain.from_sympy(sp.factor(ratio))
    check_growth(domain,cols,[domain.zero,domain.zero,root,domain.one],
                 [domain.zero,domain.zero,-root,domain.one])


if __name__=="__main__":
    generic_growth(*flat_cubic())
    print("PASS: all off-balance equal-mixed fibers excluded by finite flat specialization of exponential growth")
