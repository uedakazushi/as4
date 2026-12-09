from pathlib import Path
from fractions import Fraction
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpq_mat,fmpq
import json,time
start=time.monotonic();A=json.load(open('work/7638_fixed_kappa5_degree2_QQ_candidates.json'));U=json.load(open('work/7637_fixed_kappa5_degree2_p1000000007.json'));G=json.load(open('work/7642_kappa5_degree2_full_global_binding.json'));assert G['status'].startswith('PASS_')and G['specialization_kappa']==5 and G['valid_relations']==22 and U['nullity']==22;ctx=fmpz_mpoly_ctx.get(('k','tau'),ordering='lex');wi={w:i for i,w in enumerate(A['word_rows'])};free=A['free_coordinate_rows'];co=[]
for c in A['candidates']:
 row={}
 for a in c['weights']:
  assert not any(a['powers']);F=fmpz_mpoly(a['N'],ctx);assert F.total_degree()<=2
  for(x,y),v in F.to_dict().items():assert int(x)==0;row[wi[a['word']]*3+int(y)]=Fraction(a['q'])*int(v)
 co.append(row)
M=fmpq_mat([[fmpq(co[i].get(j,Fraction(0)).numerator,co[i].get(j,Fraction(0)).denominator)for j in free]for i in range(22)]);det=M.det();assert det and str(det)==A['nonzero_full_free_minor_determinant'];D1=json.load(open('work/7637_fixed_kappa5_degree1_p1000000007.json'));assert D1['nullity']==0;R=dict(status='PASS_COMPLETE_FIXED_KAPPA5_QQ_TAU_DEGREE2_COVECTOR_SPACE_DIM22_DEGREE1_ZERO',specialization_kappa=5,current_generic_primary='work/7613_exact_lazy208_small_coefficient_domain_block_manifest.json',ambient_rows=208,degree2_variables=624,upper_dimension=22,lower_dimension=22,exact_QQ_free22_minor_determinant=str(det),degree0_and_degree1_dimension=0,full_fixed_actual_univariate_ZZ=14014,actual_target_numerator_plusone_rejections=66,full_global_binding='work/7642_kappa5_degree2_full_global_binding.json',four_prime_reconstruction='work/7638_fixed_kappa5_degree2_QQ_candidates.json',seconds=time.monotonic()-start,scope='Fixed kappa5, unnormalized QQ[tau] covectors annihilating all actual634sources and3targets only. Not an all-kappa relation or a complete unbounded ann-module. No AS exclusion or new known unit.');Path('work/7643_complete_fixed_kappa5_degree2_space_certificate.json').write_text(json.dumps(R,indent=2)+'\n');print(R['status'],R['seconds'],flush=True)
