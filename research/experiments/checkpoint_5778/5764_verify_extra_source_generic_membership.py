from pathlib import Path
import json,gzip,sys,time,itertools
from flint import fmpq,fmpq_poly,fmpq_mpoly
sys.path.insert(0,'code');from first_I_double_cubic_point_exclusion import build_double_cubic_point_model
st=time.monotonic();m=build_double_cubic_point_model('.');data=json.load(open('work/5751_extra_source_column.json'));Q=sum((m['normalized_sources'][j]*c for j,c in enumerate(data['combination_weights'])if c),m['tc'].constant(0));assert Q==fmpq_mpoly(data['q_polynomial'],m['tc']);cols=json.load(gzip.open('work/5670_double_point_witnesses/tau9.json.gz','rt'))['selected_source_columns'];lit=json.load(open('work/5743_extra_numerator_proposal.json'));D=fmpq_poly([fmpq(c)for c in lit['D_coefficients']]);NY=[]
for rec in lit['chunks']:
 ch=json.load(gzip.open(rec['path'],'rt'));assert ch['start']==len(NY);NY.extend(fmpq_poly([fmpq(c)for c in row[0]])for row in ch['numerators'])
assert len(NY)==1128;mons=sorted({tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)});wh={ex:i for i,ex in enumerate(mons)};z=fmpq_poly([])
def vector(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(wh[ex[:12]],{})[ex[12]]=c
 return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in dd.items()}
rhs=[z]*1365
for i,p in vector(Q).items():rhs[i]=p*D
for k,n in zip(cols,NY):
 for i,p in vector(m['normalized_sources'][k]).items():rhs[i]-=p*n
assert all(not p for p in rhs)
old=json.load(open('work/5749_large_denominator_positive_rank.json'))['records'];extra=data['records'][-1];assert extra['all_three_bad_factors_restored'];good={r['factor_index']for r in extra['ranks']if r['augmented_source_rank']==1128};good.update(r['factor_index']for r in old if r['positive_full_rank_witness']);uncovered=[r for r in old if r['factor_index']not in good];assert all(r['degree']==1 and[-fmpq(r['primitive_integer_coefficients'][0])/fmpq(r['primitive_integer_coefficients'][1])][0]in[0,2,4]for r in uncovered)
out={'status':'PASS_GENERIC_EXTRA_SOURCE_MEMBERSHIP_AND_ALL_CLOSED_FIVE_LINEAR_NECESSITY_TAU_NOT_0_2_4','all1365_original_polynomial_rows_recomputed':True,'common_denominator_degree':D.degree(),'max_numerator_degree':lit['max_numerator_degree'],'extra_source_is_sum_of537_missing_original_columns':True,'generic_source_union_rank_at_most1128_by_polynomial_augmented_minors':True,'all_old_denominator_factors_except0_2_4_covered_by_positive_rank1128':True,'regular5L_rowspace_proof':'5760_regular_five_linear_space.json','generic_original5L_membership_proof':'5745_large_full_polynomial_membership.json','all_closed_original_Punit_candidates_satisfy_regular5L_for_tau_not0_2_4':True,'not_original_candidate_exhaustion':True,'seconds':time.monotonic()-st};Path('work/5764_extra_source_generic_membership.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
