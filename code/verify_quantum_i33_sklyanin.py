"""Exact Sklyanin identification of a four-quadratic quotient; no lifting theorem asserted."""
from pathlib import Path
from itertools import product
import json
import sympy as sp
from verify_double_jordan22 import candidates
from verify_clifford_ore_repeated import modular_pivots


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0);r=sp.symbols('r');x=r*r;domain=sp.QQ.frac_field(r)
    def red(e):
        num,den=sp.cancel(e).as_numer_denom()
        return sp.factor(sp.rem(num*sp.invert(den,a**4+1,a,domain=domain),a**4+1,a,domain=domain))
    A1=[1,0,0,-x,0,a*a*x,x,0];A2=[0,-1,a*a,0,1,0,0,1]
    BB=[0,a**3*(1-x),-a*(1+x),0,a**3*(x-1),0,0,0,a*x*(1-x),0,0,0,0,-2*a**3,0,0]
    values={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],BB))
    R=F.subs(values).applyfunc(red)
    q1=sp.zeros(16,1);q1[4]=2*x;q1[10]=-a*a*x*(x-1);q1[15]=a*a*(x-1)
    q2=sp.zeros(16,1);q2[6]=x+1;q2[9]=a*(x-1);q2[12]=2*a**3
    q3=sp.zeros(16,1);q3[11]=1;q3[14]=1
    q4=sp.zeros(16,1);q4[10]=x;q4[15]=-a*a
    augmented=R.row_join(q1).row_join(q2).row_join(q3).row_join(q4)
    P=sp.Matrix([[1,1,0,0],[a**3,-a**3,0,0],[0,0,1,1],[0,0,a**3/r,-a**3/r]])
    transformed=(sp.kronecker_product(P.inv(),P.inv())*augmented).applyfunc(red)
    delta=a-a**3;i=a*a;plus=r*r+2*r-1;minus=r*r-2*r-1
    coefficients=[[-i*delta/(r*r-1),i*delta/(2*r)],
                  [i*(delta*(r*r+1)-r*r+2*r+1)/plus,i*(delta*(r*r+1)+r*r-2*r-1)/plus],
                  [i*(delta*(r*r+1)-r*r-2*r+1)/minus,-i*(delta*(r*r+1)+r*r+2*r-1)/minus]]
    def pair(j,k,sign):
        v=sp.zeros(16,1);v[4*j+k]=1;v[4*k+j]=sign;return v
    relations=[];parameters=[]
    for (j,k,l),(left,right) in zip([(1,2,3),(2,3,1),(3,1,2)],coefficients):
        first=pair(0,j,-1)-left*pair(k,l,1)
        second=pair(0,j,1)-right*pair(k,l,-1)
        assert (transformed.T*first).applyfunc(red)==sp.zeros(20,1)
        assert (transformed.T*second).applyfunc(red)==sp.zeros(20,1)
        relations.extend([first,second]);parameters.append(red(left/right))
    assert red(sum(parameters)+sp.prod(parameters))==0
    # The six displayed vectors are independent in three disjoint four-word blocks.
    dual=sp.Matrix.hstack(*relations)
    left_rows=[1,4,2,8,3,12]
    assert red(dual[left_rows,:].det())==8
    sample=augmented.subs({a:2,r:2});columns=modular_pivots(sample);rows=modular_pivots(sample[:,columns].T)
    assert len(rows)==len(columns)==10
    determinant=red(augmented[rows,columns].det())
    K=sp.QQ.algebraic_field(sp.CRootOf(a**4+1,0));D=K.poly_ring(r)
    def cv(e):
        out=D.zero
        for (pa,pr),co in sp.Poly(e,a,r,domain=sp.QQ).terms():
            out+=D.convert(K.convert(co)*K.unit**pa,K)*D.gens[0]**pr
        return out
    forbidden=r*(r*r-1)*(r*r+1)*(r**4-6*r*r+1)
    def supported_on_forbidden(e):
        num,den=sp.cancel(red(e)).as_numer_denom()
        for p in [num,den]:
            current=cv(p);assert current
            for _ in range(80):
                if current.is_ground:break
                common=current.gcd(cv(forbidden));assert not common.is_ground
                current=current.exquo(common)
            assert current.is_ground
    supported_on_forbidden(determinant);supported_on_forbidden(P.det())
    for left,right in coefficients:
        supported_on_forbidden(left);supported_on_forbidden(right)
    for parameter in parameters:
        for value in [0,1,-1]:supported_on_forbidden(parameter-value)
    report={'status':'PASS','scope':'Four-quadratic quotient is the Koszul dual of a nondegenerate four-dimensional Sklyanin algebra.',
            'parameter_domain':'a4=-1; lambda=r²; lambda(lambda-1)(lambda+1)(lambda²-6lambda+1)!=0',
            'quotient_quadrics':list(map(str,[q1,q2,q3,q4])),'basis_change':str(P),
            'rank_ten_minor':{'rows':rows,'columns':columns,'determinant':str(determinant)},
            'sklyanin_coefficients':[[str(red(v)) for v in pair_] for pair_ in coefficients],
            'sklyanin_parameters':list(map(str,parameters)),'parameter_equation_residual':'zero',
            'excluded_values_test':'Every zero/pole and each alpha_i=0,+1,-1 is supported on the stated finite excluded set.',
            'normalization':'Choose c1²=v2 v3,c2²=v1 v3,c0=1,c3=v1 c1/c2, so ci/(cj ck)=1/vi.',
            'reference':'Smith–Stafford, Compositio Math.83(1992), Theorem0.3, equations(0.2.1)-(0.2.2), and the Koszul complex proof in Section5.4.',
            'consequence':'The quotient B is Koszul and Frobenius, with H_B=(1+t)^4.',
            'remaining':'Lift from B to the original candidate: certify normality/regularity of the four quadrics and the applicable Koszul transfer; all excluded parameters and infinity remain separate.'}
    (root/'certificates/quantum_i33_sklyanin_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: exact Sklyanin dual quotient, every basis/rank condition and explicit finite excluded set')


if __name__=='__main__':main()
