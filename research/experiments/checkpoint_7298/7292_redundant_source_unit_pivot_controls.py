from pathlib import Path
import sympy as S,json
k,t,F0,F1,L=S.symbols('k tau F0 F1 L');a=k+t;alpha=S.Matrix([a,1-a]);C=S.Matrix([[1,1],[k+7,t+9],[k*t+2,k*k+t+3]]);B=C*alpha;p=B[0];assert S.expand(p)==1
project=lambda v:(v-v[0]*B).applyfunc(S.expand)
D=S.Matrix.hstack(*(project(C[:,j])for j in range(2)));T=C*S.Matrix([F0,F1])+L*B;Tp=project(T);assert(Tp-D*S.Matrix([F0,F1])).applyfunc(S.expand)==S.zeros(3,1)
gamma=S.expand(T[0]-F0*C[0,0]-F1*C[0,1]);lift=S.Matrix([F0,F1])+gamma*alpha;assert(T-C*lift).applyfunc(S.expand)==S.zeros(3,1)
point={k:5,t:-5};assert C.subs(point).rank()==2 and D.subs(point).rank()==1;assert D[:,1].subs(point)==S.zeros(3,1) and D[:,0].subs(point)!=S.zeros(3,1)
r=dict(status='PASS_REDUNDANT_SOURCE_UNIT_PIVOT_WITHOUT_UNIT_COMBINATION_WEIGHTS_INDEPENDENT_SYMBOLIC_POSITIVE_WITNESS_LIFT_AND_SPECIAL_FIBER_CONTROL',known_unit_pivot_value=str(p),both_combination_weights_nonunits=['k+tau','1-k-tau'],source_combination=[str(x)for x in B],all_original_sources_kept_after_projection=True,positive_witness_lift=[str(S.expand(x))for x in lift],all_generic_symbolic_vector_identities_checked=True,special_fiber_point={'k':5,'tau':-5},original_rank=2,projected_rank=1,original_first_source_must_be_kept_at_this_point=True,scope='General module lemma controls. Redundant source mode not implemented in current native batch/inverse; current replacement determinant guard remains mandatory. No ASclassification claim.');Path('work/7292_redundant_source_unit_pivot_controls.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'])
