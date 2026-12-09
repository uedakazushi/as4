from pathlib import Path
import sympy as S,json
k,t=S.symbols('k tau');g=k+5;factors=[S.sympify(x,locals={'k':k,'tau':t})for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']];point={k:-5,t:7};assert all(f.subs(point)!=0 for f in factors)
C=S.Matrix([g,g*g]);U=S.Matrix([1,g]);T=(g+1)*C+(t-3)*U
for v in [C,U,T]:assert S.expand(g*v[0]-v[1])==0
assert all(S.expand(x)==0 for x in T-(g+1)*C-(t-3)*U);assert T.subs(point)==(g+1).subs(point)*C.subs(point)+(t-3).subs(point)*U.subs(point)
# Same uniform relation, but projection cannot be used for converse fiber membership.
Bad=S.Matrix([1,g]);assert S.expand(g*Bad[0]-Bad[1])==0
assert C.subs(point)==S.zeros(2,1)and Bad.subs(point)==S.Matrix([1,0]);assert C[1].subs(point)==Bad[1].subs(point)==0
# The actual target changes a row with nonzero symbolic drop coefficient.
bad=Bad+S.Matrix([1,0]);assert S.expand(g*bad[0]-bad[1])==g and g!=0
r=dict(status='PASS_COEFFICIENT_DOMAIN_UNIFORM_ROW_PROJECTION_POSITIVE_LIFT_UNKNOWN_NONUNIT_AND_SPECIAL_FIBER_CONVERSE_COUNTEREXAMPLE',coefficient_ring='QQ[k,tau,S15^-1]',unknown_nonunit='k+5',all15_known_factors_nonzero_at_counterexample_point=True,point={'k':-5,'tau':7},uniform_positive_witness_coefficients=['k+6','tau-3'],special_fiber_converse_false=True,changed_target_integer_plus_one_rejected=True,scope='General coefficient-domain lemma controls only. No domain assumption on the AS algebra. No new actual row deletion or AS theorem.');Path('work/7196_coefficient_domain_row_projection_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
