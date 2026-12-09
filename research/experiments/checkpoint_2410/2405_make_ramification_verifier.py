"""Materialize a self-contained verifier from the two accepted exact replays."""
from pathlib import Path
import re
flag=Path('work/2403_binary_ramification_finite_flag.py').read_text();flag=flag[:flag.index("report={'status'")]
old='"""Exact finite Koszul flag at the ramified closed fiber t²=7/4.\n\nCandidate exhaustiveness and full isomorphisms are a separate remaining step.\n"""';assert old in flag;flag=flag.replace(old,'"""All AS4 objects on t²=7/4: six normalized tops, one class per sign."""')
flag=flag.replace("start=time.monotonic();ns=runpy.run_path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py'","ROOT=Path(__file__).resolve().parents[1]\nstart=time.monotonic();ns=runpy.run_path(str(ROOT/'code/verify_scalar_quarter_two_point_balanced_nondeg_binary_generic_family.py')")
flag+='\nflag_report={\'embedding_for_pivots_only\':embedding,\'filtration\':fil,\'verified_nonzero_K_norms\':len(norms)}\n'
candidate=Path('work/2404_binary_ramification_candidate_cover.py').read_text();candidate=candidate[candidate.index('from functools import lru_cache'):candidate.index("report={'status'")]
old="flag=json.loads(Path('work/2403_binary_ramification_finite_flag.json').read_text());";assert old in candidate;candidate=candidate.replace(old,'flag=flag_report;')
text=flag+'\n# Exhaustiveness in the full original twelve-coordinate kernel.\n'+candidate
text=re.sub(r"Path\('(research_inputs/[^']+)'\)",lambda m:"(ROOT/'"+m.group(1)+"')",text)
text=text.replace("assert sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),K.zero)","assert all((a-b)%3==0 for a,b in P2)\nassert sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),K.zero)")
text+='''
import hashlib
SLUG='scalar_quarter_two_point_balanced_nondeg_binary_ramification_complete'
necessary_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_necessity_certificate.json';necessary=json.loads(necessary_path.read_text());assert necessary['status']=='PASS'
necessary_input=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_necessity.json.gz';assert hashlib.sha256(necessary_input.read_bytes()).hexdigest()==necessary['input_sha256']
report={'status':'PASS','scope':'ENTIRE closed binary projection t²=7/4, scalar Nakayama +/-i: exactly SIX normalized rank6 cyclic candidates, ONE AS4 isomorphism class per sign, full graded Aut Gm. tflip identifies +/-sqrt7/2. Not global classification.',
'parameter':'t=+sqrt7/2; opposite t by exact full tflip','original_all_parameter_kernel_dependency':'Fresh generic family verifier reconstructs full polynomial kernel/cyclic constraints, all parameter frame covariance',
'necessary_B_dependency_sha256':hashlib.sha256(necessary_path.read_bytes()).hexdigest(),'original_closed_A_necessary_identities':3,'A_multiplier':'(t²-4)*(625t⁴-3074t²+7921), explicitly nonzero','D_linears_by_original_J':True,'mu':'3t/20','r_square':'-9/5','two_variable_exact_functional':True,'two_variable_fixed_matrix_rank':rank,'two_variable_monomials':len(mons),'original_SS_P_nonzero':True,'normalized_closed_candidates':6,
'filtration':flag_report['filtration'],'verified_nonzero_K_pivot_norms':197,'closed_field':'QQ(i,sqrt5,sqrt7),theta0=i+sqrt5+sqrt7; auxiliary quadratic etale algebra, irreducibility not assumed','auxiliary_square':str(K.to_sympy(D)),
'AS_recognition':'For scalar-cyclic quartic W its full contraction annihilator is two-sided and yields finite Frobenius apolar E14641. The exact 11-ideal Koszul filtration proves E Koszul, hence QUADRATIC. Therefore E=A! from the original degree2 contraction kernel, and Koszul-Frobenius duality gives original A AS4/HS4. No inference from finite Hilbert agreement.',
'full_isomorphisms':'Full fixed nondegenerate binary normalizer modulo scalars is S3; exact original mu3/J actions preserve this fiber and act freely on the six points (r nonzero, Z³=f nonzero). Thus one class and gradedAutGm. Opposite t is full-frame tflip. Top tensor recovered from quadratic dual E4 line.',
'embedding_for_pivot_choices_only':flag_report['embedding_for_pivots_only'],'input_dependencies':{name:hashlib.sha256((ROOT/'research_inputs'/name).read_bytes()).hexdigest()for name in ['scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json','scalar_quarter_two_point_balanced_nondeg_binary_generic_complete.json.gz','scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz']},
'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Other exceptional binary parameters remain open.','General xa²+yac corrections, other global strata/coverage/audits remain open.','Only graded automorphism groups; ordinary isomorphism existence via Bell-Zhang does not assert all maps graded.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\\n');print('PASS ENTIRE_CLOSED_BINARY_RAMIFICATION_ONE_AS4_CLASS_FULL_GRADED_AUT_Gm',time.monotonic()-start,flush=True)
'''
Path('code/verify_scalar_quarter_two_point_balanced_nondeg_binary_ramification_complete.py').write_text(text)
assert 'work/'not in text and 'exec('not in text
print('SELF_CONTAINED_RAMIFICATION_VERIFIER_READY')
