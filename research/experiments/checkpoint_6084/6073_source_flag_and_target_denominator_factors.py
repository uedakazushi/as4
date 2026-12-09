from pathlib import Path
import gzip,json,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly,fmpq_mpoly_ctx,fmpq_mpoly
pc=fmpz_mpoly_ctx.get(('k','tau'));qc=fmpq_mpoly_ctx.get(('k','tau'));start=time.monotonic();records=[]
items=[]
for i in[0,1]:
 p=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity_target'+str(i)+'_integer_witness.json.gz');s=json.load(gzip.open(p,'rt'));items.append(('original_L_target'+str(i),s['common_denominator']))
s=json.load(open('work/6019_unique_Pf_proposal_exact_flag_audit.json'));items.append(('A0_selected_Pf_proposal_D',s['common_denominator']))
import math
for name,text in items:
 q=fmpq_mpoly(text,qc);clear=math.lcm(*(int(c.denominator)for c in q.to_dict().values()));p=pc.from_dict({tuple(map(int,e)):int(c*clear)for e,c in q.to_dict().items()});c,fs=p.factor();product=pc.constant(c)
 for f,e in fs:product*=f**e
 assert product==p
 records.append({'name':name,'factorization':[[str(f),e]for f,e in fs],'constant_clearer':str(clear),'integer_content':str(c)});print(name,[(list(f.degrees()),e,len(str(f)))for f,e in fs],'seconds',time.monotonic()-start,flush=True)
Path('work/6073_source_flag_and_target_denominator_factors.json').write_text(json.dumps({'status':'PASS_EXACT_SOURCE_WITNESS_DENOMINATOR_FACTORIZATION_ONLY_NOT_ALL_CLOSED_PROOF','records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
