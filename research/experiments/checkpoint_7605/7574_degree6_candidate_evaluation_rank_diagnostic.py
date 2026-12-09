from pathlib import Path
from flint import nmod_mat
import json,time
start=time.monotonic();D=json.load(open('work/7570_lazy230_rawdegree6_p1000000007.json'));P=D['prime'];nm=len(D['monomials']);records=[]
for K,T in [(5,7),(37,29),(41,31),(11,23)]:
 mv=[pow(K,a,P)*pow(T,b,P)%P for a,b in D['monomials']];values=[]
 for col in D['canonical_rref_kernel']:
  v=[0]*len(D['word_rows'])
  for i,c in col:v[i//nm]=(v[i//nm]+c*mv[i%nm])%P
  values.append(v)
 rank=nmod_mat(values,P).rank();records.append(dict(kappa=K,tau=T,candidate_evaluation_rank=rank));print('DEGREE6_CANDIDATE_EVAL_RANK',K,T,rank,flush=True)
report=dict(status='MODULAR_DEGREE6_NECESSARY_COVECTOR_EVALUATION_RANK_DIAGNOSTIC_ONLY',prime=P,necessary_QQ_dimension_upper_bound=D['nullity'],points=records,known_source_plus_target_rank_at_first_point=142,ambient_rows=230,generic_QQ_source_annihilator_rank_upper_bound=88,seconds=time.monotonic()-start,scope='Candidate modular polynomial evaluation ranks only. The admissible source-point QQ matrix has rank at least142, hence the generic QQ source annihilator rank is at most88. No generic finite-field reduction of all634 polynomial source families is asserted here. Extra actual QQ point constraints must be computed explicitly; the rank diagnostic alone proves no global identity or classification claim.');Path('work/7574_degree6_candidate_evaluation_rank_diagnostic.json').write_text(json.dumps(report,indent=2)+'\n')
