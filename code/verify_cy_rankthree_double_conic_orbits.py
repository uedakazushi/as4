"""All coefficient orbits for semisimple double conic pencils."""
from pathlib import Path
from itertools import combinations
from math import gcd
from functools import reduce
import json
import sympy as sp
from verify_cy_rankthree_binary_sextic import hankel4
from verify_cy_rankthree_constant_frobenius import transformed_relations
from verify_cy_three_commutators_reduction import Y


def main():
    root=Path(__file__).resolve().parents[1];b=sp.symbols('b:7');rho=sp.Symbol('rho',nonzero=True);scale=sp.Symbol('lambda',nonzero=True)
    B=sp.diag(1,-1/rho,1);R,M=transformed_relations(B,b);det=sp.expand(hankel4(b).det())
    supports=[]
    for size in range(1,8):
        for I in combinations(range(7),size):
            polynomial=sp.Poly(det.subs({b[i]:0 for i in range(7) if i not in I}),*b)
            if polynomial.is_zero:continue
            reflection=tuple(6-i for i in reversed(I))
            g=0 if len(I)==1 else reduce(gcd,[i-I[0] for i in I[1:]])
            supports.append({'support':list(I),'reflection':list(reflection),'normalization_degree':0 if len(I)==1 else I[1]-I[0],
                             'torus_stabilizer_order':g,'determinant_witness':{'exponents':list(polynomial.monoms()[0]),'coefficient':str(polynomial.coeffs()[0])}})
    singles=[v for v in supports if len(v['support'])==1];assert len(singles)==1 and singles[0]['support']==[3]
    count_orbits=sum(tuple(v['support'])<=tuple(v['reflection']) for v in supports)
    assert len(supports)==106 and count_orbits==60
    assert sum(v['support']==v['reflection'] for v in supports)==14
    assert hankel4([1,1,2,5,2,1,1]).det()==363
    assert hankel4([1,1,2,3,5,7,11]).det()==-1
    assert all(v['normalization_degree']<=4 for v in supports)
    assert sp.expand(hankel4([scale**i*x for i,x in enumerate(b)]).det()-scale**12*det)==0
    assert sp.expand(hankel4(list(reversed(b))).det()-det)==0
    # Fixed-pencil covariance on the original relation tensors.
    # A generators transform contragrediently to the diagonal row/column action.
    a,bb,c,d=Y;P=sp.diag(1,scale,scale,scale**2)
    expected,_=transformed_relations(B,[scale**i*x for i,x in enumerate(b)])
    # U has shifts0,2,1; pullback scales these extra shifts accordingly.
    transformed=sp.kronecker_product(P,P)*R
    assert (transformed[:,3:]-expected[:,3:]*sp.diag(1,scale**-2,scale**-1)).applyfunc(sp.expand)==sp.zeros(16,3)
    swap=sp.zeros(4)
    for i in range(4):swap[3-i,i]=1
    reflected,_=transformed_relations(B,list(reversed(b)))
    assert sp.kronecker_product(swap,swap)*R[:,3:]==reflected[:,[4,3,5]]
    sign=sp.diag(1,-1,1,-1);negative,_=transformed_relations(B.subs(rho,-rho),b)
    assert sp.kronecker_product(sign,sign)*R[:,3:]==negative[:,3:]
    # Full-support chart b0=b1=1 and its unique residual involution.
    z=sp.symbols('z2:7',nonzero=True);vec=[1,1,*z]
    inversion=[sp.cancel(vec[6]**(i-1)*vec[6-i]/vec[5]**i) for i in range(7)]
    substitution=dict(zip(z,inversion[2:]))
    assert all(sp.cancel(inversion[i].subs(substitution,simultaneous=True)-vec[i])==0 for i in range(2,7))
    # Fixed locus: b5³=b6² and b4*b6=b2*b5².
    relations=[z[3]**3-z[4]**2,z[2]*z[4]-z[0]*z[3]**2]
    G=sp.groebner(relations,z[2],z[3],z[4],z[0],z[1])
    for i in range(2,7):
        numerator=sp.together(inversion[i]-vec[i]).as_numer_denom()[0]
        assert G.reduce(numerator)[1]==0
    # Conversely i3 and i2 yield the two equations after multiplying nonzero factors.
    assert sp.expand(sp.together(inversion[3]-vec[3]).as_numer_denom()[0]-z[1]*(z[4]**2-z[3]**3))==0
    assert sp.expand(sp.together(inversion[2]-vec[2]).as_numer_denom()[0]-(z[2]*z[4]-z[0]*z[3]**2))==0
    report={'status':'PASS','scope':'Complete regularity and original-A isomorphism/aut classification for the semisimple double-conic pencil stratum.',
            'parameters':'r=rho² in k* minus{1}; b in P6 withdetH4(b)!=0. rho and-rho give the same class by column sign.',
            'quartic_rows':['b0..b4','-rho^(-1)*(b1..b5)','b2..b6'],
            'isomorphisms':'r is unchanged; b_i -> c*lambda^i*b_i or c*lambda^i*b_(6-i), c*lambda!=0.',
            'support_count':len(supports),'support_reflection_orbits':count_orbits,'support_data':supports,
            'comparison_bound':8,'full_automorphisms':'Gm times the stabilizer inGm semidirectC2; for support>=2 it is mu_d or mu_d semidirectC2, d=gcd of index differences.',
            'singleton_regular_support':[3],'singleton_automorphisms':'Gm x (Gm semidirectC2)',
            'full_support_chart':{'normalized':['b0=1','b1=1'],'involution':[str(x) for x in inversion[2:]],
                                  'extra_involution_conditions':['b5³=b6²','b4*b6=b2*b5²'],'generic_automorphisms':'Gm','fixed_locus_automorphisms':'Gm x C2'},
            'limitations':['Other conic Jordan types and rank-dropping pencils remain.','Independent audit and novelty search pending.']}
    (root/'certificates/cy_rankthree_double_conic_orbits_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS:',len(supports),'admissible supports,',count_orbits,'reflection orbits, all covariance identities and full-support fixed locus')


if __name__=='__main__':main()
