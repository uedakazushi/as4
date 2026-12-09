from pathlib import Path
import json,gzip,time,hashlib,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();pc=fmpq_mpoly_ctx.get(('k',));s=pc.gen(0);units=[s,s-2,s-4,3*s-16,2*s-3,4*s+3];records=[]
report=Path('work/7082_conditional_B_fixed_kappa3_allrows.json');passed=json.load(report.open());assert passed['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
for t in range(3):
 p=Path(f'work/7082_conditional_B_fixed_kappa3_allrows.target{t}.literal.json.gz');r=json.load(gzip.open(p,'rt'));D=fmpq_mpoly(r['common_denominator'],pc);N=[fmpq_mpoly(x,pc)for x in r['cleared_residual_source_numerators']];g=D
 for n in N:
  if n:g=g.gcd(n)
 D=D//g;N=[n//g for n in N];unknown=D;ex=[]
 for f in units:
  e=0
  while unknown and (unknown%f).is_zero():unknown=unknown//f;e+=1
  ex.append(e)
 unknown=unknown/unknown.leading_coefficient()
 literal={'target_key':r['target_key'],'common_denominator':str(D),'cleared_residual_source_numerators':list(map(str,N)),'removed_common_factor':str(g),'source_allrows_literal_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'all294_integer_report_sha256':hashlib.sha256(report.read_bytes()).hexdigest(),'scope':'Exact reduced residual rational witness only; original source prefix binding still required.'}
 dest=Path(f'work/7106_conditional_B_first_target{t}_normalized_witness.json.gz')
 with gzip.GzipFile(str(dest),'wb',mtime=0)as out:out.write((json.dumps(literal,indent=2)+'\n').encode())
 rec={'target_key':r['target_key'],'common_factor_removed_degree':int(g.total_degree()),'reduced_denominator_degree':int(D.total_degree()),'declared_six_factor_powers':ex,'unknown_remaining_denominator_degree':int(unknown.total_degree()),'unknown_remaining_denominator_monic':str(unknown),'denominator_at_original_tau3':str(D(3)),'normalized_witness':str(dest)};records.append(rec);print('EXACT_CONDITIONAL_B_DENOMINATOR',rec['target_key'],'degree',rec['reduced_denominator_degree'],'unknown',rec['unknown_remaining_denominator_degree'],'tau3nonzero',rec['denominator_at_original_tau3']!='0',flush=True)
q={'status':'PASS_ACTUAL_ALL294_IDENTITY_DERIVED_COPRIME_COMMON_DENOMINATORS_NOT_YET_ALL_CLOSED_ORIGINAL_PL_NECESSITY','records':records,'seconds':time.monotonic()-start};Path('work/7106_conditional_B_first_denominator_analysis.json').write_text(json.dumps(q,indent=2)+'\n');print(q['status'],q['seconds'],flush=True)
