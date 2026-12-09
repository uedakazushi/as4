"""Exact sparse coordinates for all remaining rank-one D/J projection types.

This verifies projection geometry and the full cyclic linear kernel only.
It makes no AS-regularity claim for the D/J families.
"""
import json
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from verify_cy_three_commutators_reduction import tensor_quad

ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_rankone_binomial_projection_atlas'
a,b,c,d=Y
tau,tauprime=s.symbols('tau tauprime',real=True)
standard=[a*b,a*d,b*b-a*a,b*c,b*d-a*c]
B=s.Matrix.hstack(*map(tensor_quad,standard))
rows=list(B.T.rref()[1]); left=B[rows,:].inv()
change={a:a+s.I*b,b:a-s.I*b,c:c,
        d:(1+tau)*c/2+s.I*(tau-1)*d/2}
G=s.Matrix([[1,1,0,0],[s.I,-s.I,0,0],
            [0,0,1,(1+tau)/2],[0,0,0,s.I*(tau-1)/2]])
assert s.factor(G.det())==tau-1
records=[]
u=s.Symbol('u',real=True)
for chi in (0,1):
    quadrics=[a*a,b*b,a*c-a*d,a*c-b*c,tau*a*c-b*d,c*d+chi*a*b]
    image=s.Matrix.hstack(*[tensor_quad(s.expand(Q.subs(change,simultaneous=True)))
                           for Q in quadrics[:5]])
    H=(left*image[rows,:]).applyfunc(s.expand)
    assert image==B*H
    determinant=s.factor(H.det())
    assert s.cancel(determinant/(tau-1)**2).is_number
    last=s.expand(quadrics[-1].subs(change,simultaneous=True))
    expected=chi*(a*a+b*b)+(1+tau)*c*c/2+s.I*(tau-1)*c*d/2
    assert s.expand(last-expected)==0
    # Explicit inversion isomorphism, over a square-root extension of the base.
    z=s.Symbol('z',nonzero=True,real=True)
    inversion={a:z*b,b:z*a,c:c,d:z*z*d}
    source=[Q.subs(tau,z*z) for Q in quadrics]
    target=[Q.subs(tau,1/z**2) for Q in quadrics]
    targetB=s.Matrix.hstack(*map(tensor_quad,target))
    rr=list(targetB.T.rref()[1])
    im=s.Matrix.hstack(*[tensor_quad(s.expand(Q.subs(inversion,simultaneous=True)))
                        for Q in source])
    hh=(targetB[rr,:].inv()*im[rr,:]).applyfunc(s.cancel)
    assert (im-targetB*hh).applyfunc(s.cancel)==s.zeros(16,6)
    assert s.factor(hh.det())!=0
    # No generic-kernel inference: all pivots are units for every u != 0.
    data=reconstruct_unit_kernel([Q.subs(tau,u+1) for Q in quadrics],(u,),(u,))
    assert data['kernel'].shape==(66,12)
    records.append({'chi':chi,'five_space_change_determinant':str(determinant),
                    'uniform_kernel_dimension':12,'free_rows':data['free_rows'],
                    'constraint_rank':data['uniform_constraint_rank'],
                    'inverted_parameter':'u=tau-1 only',
                    'full_original_right_and_independent_left_cycles':True})
M=s.Matrix([[(1+tau)/2,s.I*(tau-1)/4],[s.I*(tau-1)/4,0]])
assert s.factor(M.det())==(tau-1)**2/16
assert s.factor(s.trace(M)**2-4*M.det())==tau
N=M.subs(tau,0)-s.eye(2)/4
assert N!=s.zeros(2) and N*N==s.zeros(2)
invariant=4*(tau+1)**2/(tau-1)**2
assert s.cancel(invariant-invariant.subs(tau,tauprime)+
    16*(tau-tauprime)*(tau*tauprime-1)/((tau-1)**2*(tauprime-1)**2))==0
z=s.Symbol('z',nonzero=True)
eplus=(z+1)**2/4;eminus=(z-1)**2/4
assert s.expand(eplus+eminus-s.trace(M).subs(tau,z*z))==0
assert s.expand(eplus*eminus-M.det().subs(tau,z*z))==0
report={'status':'PASS','scope':'Geometric reparametrization of D0,D1,J0,J1 and T0/T1; not their AS classification.',
 'quadrics':['a²','b²','ac-ad','ac-bc','tau ac-bd','cd+chi ab'],
 'domain':'chi=0 or1,tau!=1',
 'GL4_change':'a->a+i b,b->a-i b,c->c,d->((1+tau)c+i(tau-1)d)/2;det=tau-1',
 'mixed_pairing':'K=[[1,1],[1,tau]], det=tau-1',
 'binary_matrix':[[str(x) for x in row] for row in M.tolist()],
 'type_dictionary':{'tau!=0,+/-1':'D_chi(lambda),lambda=((sqrt(tau)-1)/(sqrt(tau)+1))²',
                    'tau=0':'J_chi (nonsemisimple, not scalar)',
                    'tau=-1':'T_chi',
                    'tau=1':'Excluded rank drop of the change; no conclusion',
                    'two nonzero entries in K':'S_chi, separate already classified/excluded scalar type'},
 'geometric_isomorphisms':'For nonzero tau,tauprime!=1: samechi and tauprime=tau or1/tau. tau0 is the separate J_chi orbit.',
 'explicit_inversion':'diag/block monomial a->sqrt(tau)b,b->sqrt(tau)a,c->c,d->tau d;det=-tau²',
 'coverage_argument':'After the traceful shear, S² kernel has two square axes and the nondegenerate binary top factors cd. Mixed pairing K is invertible. Independent row/column scalings and permutations reduce its 4/3/2 nonzero entries to K_tau(tau!=0,1)/K_0/diagonal. The residual S² term is chi ab, with chi=0 or1. Thus all remaining D/J types are covered; scalar types are separate.',
 'kernel_checks':records,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['No AS4 regularity/exclusion assertion for D0,D1,J0,J1.','No coverage of other U0 pencils or the global classification.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS SPARSE_BINOMIAL_DJ_GEOMETRIC_COVER_ALL_FIBER_KERNELS',flush=True)
