from pathlib import Path
import json,gzip,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau','unused'));k,tau,_=pc.gens();known=[('k',k),('tau',tau),('k_minus1',k-1),('k_plus1',k+1),('k_plus2',k+2),('two_k_plus1',2*k+1),('tau_minus2',tau-2),('tau_minus4',tau-4),('delta',k*k-k*tau+2*k+1),('k2_plus1',k*k+1)];inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity.json'));reports=[]
for path in inp['integer_literals']:
 obj=json.load(gzip.open(path,'rt'));D=fmpq_mpoly(obj['common_denominator'],pc);remaining=D;factors=[];product=pc.constant(1)
 for name,f in known:
  e=0
  while not remaining%f:remaining//=f;product*=f;e+=1
  if e:factors.append({'name':name,'power':e})
 assert product*remaining==D
 r={'witness':path,'target_key':obj['target_key'],'original_D_terms':len(D),'original_degrees':list(map(int,D.degrees())),'extracted_known_factors':factors,'remaining_terms':len(remaining),'remaining_degrees':list(map(int,remaining.degrees())),'remaining_polynomial':str(remaining)};reports.append(r);print({k:v for k,v in r.items()if k!='remaining_polynomial'},'seconds',time.monotonic()-st,flush=True)
out={'status':'PASS_OLD_GENERIC_DENOMINATOR_KNOWN_FACTOR_EXTRACTIONS_EXACT_REBUILT_NOT_CLOSED_COVER','reports':reports,'seconds':time.monotonic()-st};Path('work/6317_old_generic_denominator_known_factor_scan.json').write_text(json.dumps(out,indent=2)+'\n')
