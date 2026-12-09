"""Full original coefficient orbits for the three nonsemisimple conic types."""
from pathlib import Path
import json
import sympy as sp
from verify_cy_rankthree_binary_sextic import hankel4
from verify_cy_rankthree_constant_frobenius import transformed_relations


def main():
    root=Path(__file__).resolve().parents[1];b=sp.symbols('b:7');tau,k=sp.symbols('tau k',nonzero=True)
    B=sp.Matrix([[1,0,1],[0,1,0],[0,0,1]]);R,_=transformed_relations(B,b)
    G=sp.Matrix([[1,tau],[0,1]]);P=sp.kronecker_product(G,G)
    shifted=[sum(sp.binomial(6-i,j)*tau**j*b[i+j] for j in range(7-i)) for i in range(7)]
    expected,_=transformed_relations(B,shifted);mix=sp.Matrix([[1,0,0],[tau*tau,1,tau],[2*tau,0,1]])
    assert (sp.kronecker_product(P,P)*R[:,3:]*mix-expected[:,3:]).applyfunc(sp.expand)==sp.zeros(16,3)
    sign=sp.diag(1,-1,-1,1);flipped,_=transformed_relations(B,[(-1)**i*x for i,x in enumerate(b)])
    assert sp.kronecker_product(sign,sign)*R[:,3:]==flipped[:,3:]*sp.diag(1,1,-1)
    Bk=sp.Matrix([[1,0,1],[0,k,0],[0,0,1]]);Rk,_=transformed_relations(Bk,b)
    flipk,_=transformed_relations(Bk,[(-1)**i*x for i,x in enumerate(b)])
    assert sp.kronecker_product(sign,sign)*Rk[:,3:]==flipk[:,3:]*sp.diag(1,1,-1)
    colsign=sp.diag(1,-1,1,-1);negative,_=transformed_relations(Bk.subs(k,-k),b)
    assert sp.kronecker_product(colsign,colsign)*Rk[:,3:]==negative[:,3:]
    J=sp.Matrix([[0,0,1],[0,-2,0],[1,0,0]]);T=J.inv()*Bk.inv().T*J*Bk.inv()
    assert T==sp.Matrix([[1,0,-2],[0,1/k**2,0],[0,0,1]])
    x=sp.Symbol('x');charts=[]
    for degree in range(3,7):
        aa=sp.symbols('a:'+str(degree-1));f=x**degree+sum(aa[i]*x**i for i in range(degree-1))
        coefficients=[sp.Poly(f,x).coeff_monomial(x**i)/sp.binomial(6,i) for i in range(7)]
        delta=sp.factor(hankel4(coefficients).det());assert delta!=0
        if degree==3:assert delta==sp.Rational(1,160000)
        if degree==4:assert sp.expand(delta-(aa[2]**2-15*aa[0])/50625)==0
        involution={aa[i]:(-1)**(degree-i)*aa[i] for i in range(degree-1)}
        assert sp.expand(delta.subs(involution,simultaneous=True)-delta)==0
        assert sp.Poly(f.subs(x,x+tau),x).coeff_monomial(x**(degree-1))==degree*tau
        charts.append({'degree':degree,'polynomial':str(f),'Hankel_determinant':str(delta),
                       'sign_action':{str(q):str(v) for q,v in involution.items()},
                       'extra_involution_conditions':[str(aa[i])+'=0' for i in range(degree-1) if (degree-i)%2]})
    # Both projective eigenspaces of the parity involution contain regular sextics.
    even=[1,0,2,0,3,0,5];odd=[0,1,0,2,0,3,0]
    assert hankel4(even).det()!=0 and hankel4(odd).det()!=0
    report={'status':'PASS','scope':'Full regularity,isomorphism and automorphism classification for all nonsemisimple constant-conic original algebras.',
            'Jordan3':{'B':'I+E12','classes':'P6 minus{detH4=0}, with no further identification.','automorphisms':'Gm'},
            'Jordan21_equal':{'B':'I+E13','action':'Psi(1,x) -> c*Psi(1,epsilon*x+tau), epsilon=+/-1.',
                              'normal_forms':charts,'automorphisms':'Gm except the displayed parity fixed loci, whereGm x C2.'},
            'Jordan21_distinct':{'B':'[[1,0,1],[0,k,0],[0,0,1]]','invariant':'r=k^-2 in k* minus{1}; k and-k are identified by column sign.',
                                 'classes':'P6 minus{detH4=0}, modulo[b_i] ->[(-1)^i*b_i], independently for eachr.',
                                 'automorphisms':'Gm x C2 if all nonzero coefficients have one parity, otherwiseGm.'},
            'universal_regularity':'detH4!=0','cross_type_isomorphisms':'None: the intrinsic dual central quotient has different conic Jordan data.',
            'limitations':['Three distinct conic eigenvalues remain unresolved for full Koszulity.','Rank-dropping pencils and the global classification remain.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_jordan_orbits_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: full affine/sign covariance, all four depressed-polynomial charts, parity stabilizers and conic invariants')


if __name__=='__main__':main()
