from pathlib import Path
from fractions import Fraction
from flint import nmod_mat
import json
D=json.load(open('work/7334_global_constant_covector_anchor_search.json'));F=json.load(open('work/7310_current_candidate_finite_matrix.json'));P=F['prime'];K=F['kappa'];T=F['tau'];sf=[K,T,T-2,T-4,K*K-K*T+2*K+1,K-1,K+1,(K+5)*T-6*K+6,(5*K+1)*T+6*K-6,K-2,2*K-1,K-8,8*K-1,K-3,3*K-1];fv={w:row for w,row in zip(F['word_rows'],F['row_values'])};results=[]
for r in D['results']:
 assert len(r['accepted'])==r['modular_nullity']and r['failed_exact_anchor_identities']==0 and r['failed_rational_reconstructions']==0
 columns=[];failure=[]
 for candidate in r['accepted']:
  vector=[]
  for j,key in enumerate(F['keys']):
   value=0
   for a in candidate['weights']:
    q=Fraction(a['coefficient_q']);assert q.denominator%P;alpha=q.numerator%P*pow(q.denominator,-1,P)%P
    for factor,e in zip(sf,a['coefficient_known_factor_powers']):alpha=alpha*pow(factor,e,P)%P
    value=(value+alpha*fv[a['word']][j])%P
   vector.append(value)
  columns.append(vector);bad=next((i for i,x in enumerate(vector[:F['source_count']])if x),None);failure.append(None if bad is None else dict(source_key=F['keys'][bad],nonzero_modular_value=vector[bad]))
 residual=[[columns[c][j]for c in range(len(columns))]for j in range(F['source_count'])];rank=nmod_mat(residual,P).rank()if columns else 0;bound=r['modular_nullity']-rank;assert bound>=0
 results.append(dict(strategy=r['strategy'],polynomial_anchor_matrix_modular_rank=r['modular_rank'],polynomial_anchor_modular_nullity=r['modular_nullity'],finite_all_source_constraints_on_complete_modular_kernel_rank=rank,combined_constraints_modular_rank=r['modular_rank']+rank,variables=r['variables'],characteristic_zero_global_constant_covector_dimension_upper_bound=bound,first_actual_source_counterexamples_to_each_fixed_candidate=failure,all_fixed_candidate_scalar_denominators_admissible=True,all_finite_point_known_units_nonzero=True,proof='The exact anchor polynomial coefficient matrix has characteristic-zero nullity at most the modular nullity, since all scalar denominators are admissible. The equally many independently exact QQ reconstructed covectors reduce to an independent GF basis, so they form the entire QQ anchor kernel. Restrict the full actual rational source matrix at the admissible closed point to this QQ basis. Its displayed fixed-covector coefficients and source arithmetic have admissible modular reduction; its modular rank bounds its QQ rank from below. Consequently the QQ dimension of global constant covectors is at most anchor_nullity minus this rank. This argument does not assume a lift of an arbitrary modular witness.'))
r=dict(status='PASS_GLOBAL_CONSTANT_COVECTOR_DIMENSION_BOUNDS_FROM_ANCHOR_POLYNOMIAL_COEFFICIENTS_PLUS_FULL_FINITE_SOURCE_CONSTRAINTS',results=results,source_anchor_search='work/7334_global_constant_covector_anchor_search.json',full_actual_finite_chain='work/7310_current_candidate_finite_matrix.json',scope='Only constant QQ coefficient covectors in each explicitly specified known-unit row normalization. This is NOT nonmembership, not absence of higher-degree/rational covectors, not a field-rank upper bound, and not a classification result.');Path('work/7335_global_constant_covector_finite_closure.json').write_text(json.dumps(r,indent=2)+'\n');print([(x['strategy'],x['characteristic_zero_global_constant_covector_dimension_upper_bound'],x['first_actual_source_counterexamples_to_each_fixed_candidate'])for x in results])
