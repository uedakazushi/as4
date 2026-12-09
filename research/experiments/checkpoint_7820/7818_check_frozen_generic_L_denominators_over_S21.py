from pathlib import Path
import gzip,json,hashlib
from flint import fmpz_mpoly_ctx,fmpz_mpoly
ctx=fmpz_mpoly_ctx.get(('k','tau'))
sn=['k','tau','tau-2','tau-4','k^2-k*tau+2*k+1','k-1','k+1','(k+5)*tau-6*k+6','(5*k+1)*tau+6*k-6','k-2','2*k-1','k-8','8*k-1','k-3','3*k-1','k-5','5*k-1','k+2','2*k+1','k+5','5*k+1']
sf=[fmpz_mpoly(s,ctx) for s in sn]
d=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity.json'));out=[]
for path in d['integer_literals']:
 data=json.load(gzip.open(path,'rt'));D=fmpz_mpoly(data['common_denominator'],ctx);N=D;ex=[]
 for f in sf:
  e=0
  while True:
   q,r=divmod(N,f)
   if not r:N=q;e+=1
   else:break
  ex.append(e)
 rebuilt=N
 for f,e in zip(sf,ex):rebuilt*=f**e
 assert rebuilt==D
 out.append({'literal':path,'literal_gzip_sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest(),'known21_factor_exponents':ex,'remaining_denominator':str(N),'remaining_denominator_terms':len(N),'remaining_denominator_degrees':list(map(int,N.degrees())),'all_denominator_factors_known_S21':N.is_constant()})
prior=json.load(open('work/6317_old_generic_denominator_known_factor_scan.json'))['reports']
for r,p in zip(out,prior):
 assert fmpz_mpoly(r['remaining_denominator'],ctx)==fmpz_mpoly(p['remaining_polynomial'],ctx)
 r['same_unknown_remainder_as_old_6317']=True
 r['prior_diagnostic']='work/6317_old_generic_denominator_known_factor_scan.json'
Path('work/7818_frozen_generic_L_denominator_S21_division.json').write_text(json.dumps({'status':'PASS_EXACT_FACTOR_STRIPPING_AND_INTEGER_RECONSTRUCTION_DIAGNOSTIC','known_factors':sn,'records':out,'scope':'Only denominator exact division. A shortcut to all-closed L needs constant remaining denominators and all original source/target bindings; nonconstant residuals do not disprove L necessity.'},indent=2)+'\n')
for r in out:print('EXACT_S21_DENOMINATOR_REMAINDER',r['remaining_denominator_terms'],r['remaining_denominator_degrees'],r['all_denominator_factors_known_S21'],str(r['remaining_denominator'])[:500])
