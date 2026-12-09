"""Finite flat apolar family at lambda=0; generic Koszulity is proved by the bar argument."""
from pathlib import Path
from itertools import product
import json
import sympy as sp
from verify_double_jordan22 import candidates,WORDS
from verify_clifford_ore_repeated import modular_pivots


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0);x=sp.symbols('lambda');domain=sp.QQ.frac_field(x)
    def red(e):
        num,den=sp.cancel(e).as_numer_denom()
        return sp.factor(sp.rem(num*sp.invert(den,a**4+1,a,domain=domain),a**4+1,a,domain=domain))
    A1=[1,0,0,-x,0,a*a*x,x,0];A2=[0,-1,a*a,0,1,0,0,1]
    BB=[0,a**3*(1-x),-a*(1+x),0,a**3*(x-1),0,0,0,a*x*(1-x),0,0,0,0,-2*a**3,0,0]
    values={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],BB))
    wc=w.subs(values).applyfunc(red)
    special_B=[0,a,a**3,0,-a,0,0,0,0,0,0,0,0,-2*a,0,0]
    t_values={u[2*j]:A1[j].subs(x,0) if hasattr(A1[j],'subs') else A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],special_B))
    wt=w.subs(t_values).applyfunc(red)
    transformed=sp.Matrix([red(co*a**(sum(letter>=2 for letter in word)-1)) for word,co in zip(WORDS,wt)])
    assert (wc.subs(x,0)-transformed).applyfunc(red)==sp.zeros(256,1)
    # Cyclic identity at every parameter, checked coefficient by coefficient.
    eigen=[a,a,-a,-a];word_index={word:j for j,word in enumerate(WORDS)}
    for word,co in zip(WORDS,wc):
        previous=word[1:]+word[:1]
        assert red(eigen[word[0]]*wc[word_index[previous]]+co)==0
    reports=[]
    for n,expected in [(1,4),(2,6),(3,4),(4,1)]:
        flat=sp.Matrix(4**n,4**(4-n),list(wc))
        sample=flat.subs({a:2,x:0});rows=modular_pivots(sample.T);columns=modular_pivots(sample[rows,:])
        assert len(rows)==len(columns)==expected
        small=flat[rows,columns];determinant=red(small.det())
        determinant_at_zero=red(determinant.subs(x,0))
        sp.invert(determinant_at_zero,a**4+1,a)
        coordinates=(flat[:,columns]*small.inv()).applyfunc(red)
        assert (coordinates*flat[rows,:]-flat).applyfunc(red)==sp.zeros(*flat.shape)
        assert coordinates[rows,:]==sp.eye(expected)
        # Every denominator is a unit at the chosen special fiber.
        for e in coordinates:
            den=sp.denom(sp.cancel(e));sp.invert(den.subs(x,0),a**4+1,a)
        reports.append({'degree':n,'rank':expected,'rows':rows,'columns':columns,
                        'minor':str(determinant),'minor_at_zero':str(determinant_at_zero),
                        'coordinate_matrix':str(coordinates),'factorization_residual':'zero'})
    report={'status':'PASS','scope':'Finite free apolar deformation at lambda=0; the all-degree generic Koszul argument is in the proof.',
            'base':'Q[a]/(a4+1), localized polynomial parameter ring at lambda=0',
            'flat_graded_ranks':[1,4,6,4,1],'flattenings':reports,
            'cyclic_identity':'all 256 coefficients zero','special_fiber':'w(0)=a^-1 diag(1,1,a,a)^tensor4 w_T',
            'generic_consequence':'Over Q(zeta8)(lambda), E is Koszul and E! is AS-regular of global dimension four, H=(1-t)^-4.',
            'specialization_consequence':'Every lambda transcendental over Q in an algebraically closed characteristic-zero field is regular.',
            'limits':'No assertion of a single Zariski-open regularity locus, no conclusion for all algebraic lambda or infinity; independent audit pending.'}
    (root/'certificates/quantum_i33_generic_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: finite flat apolar deformation, exact special T fiber and every cyclic coefficient')


if __name__=='__main__':main()
