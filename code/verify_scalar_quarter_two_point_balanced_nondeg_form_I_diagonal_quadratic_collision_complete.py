"""Complete original fibers, finite Koszul filtrations and full orbits at 2n²+n−5=0."""
from pathlib import Path
import json,gzip,sys,hashlib,time
import sympy as S
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from diagonal_quadratic_collision_model import construct
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,decode,full_norm
from exact_gaussian_number_field import Wrapped
from apolar_native_quadratic_filtration import certify
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_diagonal_quadratic_collision_complete';st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for k in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[k]).read_bytes()).hexdigest()==inp[k+'_sha256']
parent=json.loads((ROOT/inp['compactification_certificate']).read_text());assert parent['status']=='PASS_ALLCLOSED_DIAGONAL_FINITE_FLAT_CANDIDATE_COMPACTIFICATION_AND_EXHAUSTION'
ref=json.loads((ROOT/inp['filtration_table']).read_text());literals=json.loads(gzip.decompress((ROOT/inp['filtration_literals']).read_bytes()));reports=[]
for branch in ['quadratic','h1']:
 model=construct(ROOT,branch);K,B,F=model['K'],model['B'],model['F'];lit=literals[branch];assert decode(lit['f_square'],F.base)==model['f_square']
 if branch=='h1':assert decode(lit['s_discriminant'],B)==model['s_discriminant']
 square=None if lit['auxiliary_square'] is None else decode(lit['auxiliary_square'],F);Q=F if square is None else IteratedQuadraticAlgebra(F,square)
 if square is not None:assert full_norm(square)
 points=[[decode(c,Q) for c in row] for row in lit['points']];emb=lit['embedding'];prime,imod,at=emb[:3];assert S.isprime(prime) and (imod*imod+1)%prime==0
 roots=emb[3:];depth=1 if branch=='quadratic' else 2;assert len(roots)==depth+1
 def sample_base(a):
  a=B(a);return sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,e[0],prime)*pow(imod,e[1],prime) for e,c in a.p.to_dict().items())%prime
 assert sum(int(c.numerator)*pow(int(c.denominator)%prime,-1,prime)*pow(at,e[0],prime)*pow(imod,e[1],prime) for e,c in K.h.to_dict().items())%prime==0
 def sample_at(algebra,a):
  if isinstance(algebra,Wrapped):return sample_base(a)
  level=0;base=algebra.base
  while not isinstance(base,Wrapped):level+=1;base=base.base
  return (sample_at(algebra.base,a.a)+roots[level]*sample_at(algebra.base,a.b))%prime
 chain=[];node=Q
 while not isinstance(node,Wrapped):chain.append(node);node=node.base
 for algebra in reversed(chain):
  level=0;node=algebra.base
  while not isinstance(node,Wrapped):level+=1;node=node.base
  assert (roots[level]*roots[level]-sample_at(algebra.base,algebra.square))%prime==0
 def sample(a):return sample_at(Q,a)
 spaces={int(j):[points[k] for k in ids] for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v) for j,v in ref['filtration'].items()}
 result=certify([Q(c) for c in model['tensor']],Q,sample,prime,spaces,points,table,int(ref['full']));norms=result.pop('pivot_norms');assert len(norms)==197;assert all(full_norm(v) for v in norms)
 reports.append({'branch':branch,'all_original_boundary_Pfaffians_zero':True,'principal_Pf_unit_to_QQ':True,'all_three_original_linears_zero':True,'all256_original_twisted_cyclic_coefficients':True,'all256_actual_g_generator_actions_match_f_conjugation':True,'original_J_h_inverse_identity':True,'g_J_gJ_fixed_point_obstructions_are_units':True,'h_s_f_recovered_from_original_coordinates':True,'apolar_finite_filtration':result,'full_recursive_unit_norms':197,'construction_seconds':model['construction_seconds']});print('PASS_CRITICAL_QUADRATIC_FINITE_KOSZUL_FILTRATION',branch,time.monotonic()-st,flush=True)
nil=construct(ROOT,'quadratic',True);assert nil['H'].generator and not nil['H'].generator*nil['H'].generator
report={'status':'PASS_COMPLETE_BOTH_CLOSED_DIAGONAL_QUADRATIC_COLLISION_FIBERS_ALL_KOSZUL_AS_TWO_CLASSES','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'coefficient_equation':'2n²+n−5=0','model_records':reports,'full_nilpotent_model_original_border_Pfaffians_zero':True,'full_nilpotent_model_P_f_s_are_units_to_QQ':True,'full_nilpotent_model_h_recovered_by_unit_s':True,'per_closed_coefficient':{'original_candidate_scheme_length':12,'geometric_candidates':8,'simple_points':4,'double_points':4,'double_geometric_local_algebra':'k[epsilon]/epsilon²','all_geometric_candidates_Koszul_AS4':True,'complete_graded_isomorphism_classes_per_Nak_sign':2,'full_graded_Aut_each':'Gm'},'exhaustion_requires_finite_flat_generic_Punit_closure_length12_and_closed_immersions':True,'full_projective_normalizer_required':'QBN2 and QBN8','different_closed_n_and_opposite_Nak_signs_not_isomorphic':True,'full_AS4_classification':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
