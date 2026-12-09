from pathlib import Path
p=Path('work/5481_global_tzero_synthesis_probe.py').read_text();a=p.index('st=time.monotonic();');b=p.index("report={'status'");body=p[a:b]
body=body.replace("open('research_inputs/", "open(Path(root)/'research_inputs/")
# The original simple string replacement above needs a closing parenthesis only for open(...);
# use explicit source paths instead, so no working-directory dependency remains.
body=p[a:b].replace("open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json')","open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json')").replace("open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json')","open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json')")
insert='''from functools import cache
@cache
def pf(ix):
 if not ix:return o
 return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
P=pf(tuple(range(6)));assert P.compose(*sub)==P
assert all(p.compose(*sub)==v for p,v in zip(TV,V))
assert all(N[row][j]==ctx.constant(int(i==j))for i,row in enumerate(family['compact_free_rows'])for j in range(12))
assert all((2*ex[0]+4*ex[1]+sum(w*e for w,e in zip(vc,ex[2:])))%6==3 for ex in P.monoms())
'''
body=body.replace('Hctx=',insert+'Hctx=',1)
body+='''assert -hc.resultant(hc.derivative(0),0)==Delta
# Coefficient orbit invariants and the disjoint closed-stratum partition.
cc=fmpq_mpoly_ctx.get(('q','x','y'));Q,X,Y=cc.gens();unit=Q**6-1;delta=X*X*Y*Y-4*X**3-4*Y**3+18*X*Y-27
assert not divmod(delta.compose(Q,Q*Q*X,Q**4*Y)-delta,unit)[1]
assert not divmod((X*Y).compose(Q,Q*Q*X,Q**4*Y)-X*Y,unit)[1]
assert not divmod((X**3-Y**3).compose(Q,Q*Q*X,Q**4*Y)-(X**3-Y**3),unit)[1]
'''
module='''"""All closed AS classification of the entire first-I t=0 coefficient plane.

The exact global tensor actions and existence identities are newly replayed.
Closed AS sufficiency and finite fiber catalogs use the pinned parent proofs.
"""
from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly

def verify_tzero_all_closed_classification(root):
'''+''.join(' '+ln+'\n'for ln in body.splitlines())+''' return {'status':'PASS_ENTIRE_FIRST_I_TZERO_ALL_CLOSED_AS_CLASSIFICATION_AND_EXISTENCE_IFF_DELTA_NONZERO','compact_D_weights':vc,'all792_global_kernel_D_covariances':True,'all_frame_D_covariances':True,'all256_real_and_imag_global_J_tensor_identities':True,'reflection_squared_identity_on_all12_compact_coordinates':True,'reflection_preserves_original_P_exactly':True,'D_transforms_P_by_q_cubed':True,'compact_free_rows_identity_all_closed':True,'marked_cubic_discriminant_equals_Delta':True,'marked_root_alpha_remainder_degree_at_most_two_with_constant_minus5':True,'diagonal_Delta_factorization':'(n-3)^3(n+1)','xy_one_Delta_factorization':'-4(q+1)^2/q','Delta_xy_and_diagonal_zero_locus_preserved_by_full_finite_group':True,'full_isomorphism_test':'12 explicit projective actions D(q) or D(q)J, q^6=1','AS_existence_iff':'Delta(x,y)!=0','all_Punitrank6_geometric_candidates_on_Delta_unit_are_Koszul_AS':True,'closed_candidate_atlas':['xy=1 parent finite models','x³=y³ normalized diagonal parent models','U Sunit quadratic orbit surface','U Szero K-family'],'full_AS4_complete':False,'all_parent_catalogs_recomputed':False,'seconds':time.monotonic()-st}
'''
Path('code/first_I_tzero_all_closed_classification.py').write_text(module)
print('ENTIRE_TZERO_HELPER_READY')
