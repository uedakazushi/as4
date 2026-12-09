from pathlib import Path
import json,gzip,time
from flint import fmpz_mpoly_ctx,fmpz_mpoly
st=time.monotonic();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity.json'));ctx=fmpz_mpoly_ctx.get(('k','tau'));k,tau=ctx.gens();out=[]
for path in inp['integer_literals']:
 d=json.load(gzip.open(path,'rt'));p=fmpz_mpoly(d['common_denominator'],ctx);at2=p.compose(k,ctx.constant(2));print('TARGET',d['target_key'],'D_TERMS',len(p),'D_AT_TAU2_ZERO',not at2,flush=True);scalar,factors=p.factor();row={'target':d['target_key'],'integer_content':str(scalar),'factors':[(str(f),e)for f,e in factors],'at_tau2_zero':not at2,'status':'DENOMINATOR_FACTOR_AUDIT_ONLY_NO_CLOSED_EXTENSION_PROOF'};out.append(row);print('FACTORS',row,flush=True)
Path('work/5929_generic_linear_denominator_strata.json').write_text(json.dumps({'records':out,'seconds':time.monotonic()-st},indent=2)+'\n')
