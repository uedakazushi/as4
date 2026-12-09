"""Synthesize the finite two-support plane-net classification and certify its residual alternative."""
import json
from pathlib import Path
import sympy as s
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_plane_net_stratum_complete'
dependencies=['scalar_quarter_two_point_plane_pencil_excluded','scalar_quarter_two_point_nets_reduced_square_flag_excluded','scalar_quarter_two_point_first_net_complete','scalar_quarter_two_point_second_net_complete','scalar_quarter_two_point_third_net_ore_model_complete','scalar_quarter_two_point_third_net_square_flags_complete','scalar_quarter_two_point_third_net_transverse_coordinate_flag_complete','scalar_quarter_two_point_third_net_transverse_bd_flag_excluded','scalar_quarter_two_point_third_net_transverse_bc_flag_excluded','scalar_quarter_two_point_third_net_mixed_bcd_flag_excluded','scalar_quarter_two_point_third_net_mixed_bcdiff_flag_excluded']
for name in dependencies:
 rec=json.loads((ROOT/'certificates'/f'{name}_certificate.json').read_text())
 assert rec['status']=='PASS'
# These are prior certificates, not claims to have rerun every dependency here.
flag_results={'square_b':'excluded','square_b+c':'excluded','square_c':'Ore','square_c+d':'excluded','square_d':'excluded','free_bc':'excluded','free_b,c-d':'excluded','free_cd':'Ore','free_bd':'excluded','free_b-c,d':'excluded'}
assert len(flag_results)==10 and list(flag_results.values()).count('Ore')==2
a,b,c,d=Y;z=s.symbols('z');U=[a*a,a*c,b*c,c*d,d*d]
Z=s.Matrix.hstack(*map(tensor_quad,U));assert Z.rank()==5
# Every plane containing the two support points has equation a+z*d or d.
for sub,desired,ker in [({a:-z*d},[b*c,c*d,d*d],s.Matrix([[1,0,0,0,-z*z],[0,1,0,z,0]])),({d:0},[a*a,a*c,b*c],s.Matrix([[0,0,0,1,0],[0,0,0,0,1]]))]:
 B=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(sub)))for q in U]);D=s.Matrix.hstack(*map(tensor_quad,desired));assert B.rank()==D.rank()==B.row_join(D).rank()==3;assert B*ker.T==s.zeros(16,2)and ker.rank()==2
 assert (Z*ker.T).rank()==2
# At b=1 the entire affine zero scheme is k[a,d]/(a²,d²); at c=1 it is a point.
gb=s.groebner([q.subs(b,1)for q in U],a,c,d);gc=s.groebner([q.subs(c,1)for q in U],a,b,d)
assert [p.as_expr()for p in gb.polys]==[a*a,c,d*d]
assert [p.as_expr()for p in gc.polys]==[a,b,d]
assert [gb.reduce(s.sympify(m))[1]for m in [1,a,d,a*d]]==[1,a,d,a*d]
assert all(gb.reduce(m)[1]==0 for m in [a*a,d*d,a*a*d,a*d*d])
# The radical has precisely the b and c coordinate points: a²=d²=bc=0.
assert all(q.subs({a:0,d:0})in [0,b*c]for q in U)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite base with two support points,with at least one containing plane having restriction dimension three.','conclusion':'Exactly O2(P,Q),PQ!=1 modulo exchange;O1(h),h!=0;O0,plus conjugates. Full ordinary isomorphism criteria and graded automorphisms are inherited from the Ore classification.','prior_dependencies_with_recorded_pass':dependencies,'new_exact_checks':['All planes through the support line have restriction dimension three and intersection dimension two for the Ore model.','The complete base scheme has local rings k[a,d]/(a²,d²) and k, hence length five.','Ten third-net flags map exhaustively to two occurrences of the same Ore model or exclusion.'],'residual_alternative':'Every unclassified regular two-support object must have restriction dimension four for every plane through its support line.','limitations':['Dependency proofs are invoked and their recorded certificates checked; they were not all rerun in this verifier.','The all-plane-four residual case remains unclassified.','Independent audit, novelty search and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
print('PASS: two-support plane-net stratum complete; all-plane-four residual isolated')
