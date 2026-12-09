from pathlib import Path
import json,gzip,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();old=fmpq_mpoly_ctx.get(('k','tau'));hom=fmpq_mpoly_ctx.get(('k','v','d'));new=fmpq_mpoly_ctx.get(('k',));K=new.gen(0);inventory=json.load(open('work/6092_kplusone_closed_exception_factor_inventory.json'));R=fmpq_mpoly(next(f for f,e in inventory['records'][0]['factors']if fmpq_mpoly(f,new).degrees()[0]==67),new);report=[]
def specialize(text):
 p=fmpq_mpoly(text,old)
 if not p:return new.constant(0),0
 M=max(int(e[1])for e in p.to_dict());h=hom.from_dict({(int(e[0]),int(e[1]),M-int(e[1])):c for e,c in p.to_dict().items()});return h.compose(K,(K+1)**2,K),M
for target in[0,1]:
 path='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity_target'+str(target)+'_integer_witness.json.gz';s=json.load(gzip.open(path,'rt'));items=[i for i,p in enumerate(s['cleared_residual_source_numerators'])if p!='0'];checks=[]
 for i in items[:8]:
  v,M=specialize(s['cleared_residual_source_numerators'][i]);q=v//R;divisible=q*R==v;checks.append({'index':i,'degree':int(v.degrees()[0])if v else-1,'k_clearer':M,'R67_divides_specialized_numerator':divisible});print('PARENT_NUMERATOR_CURVE_R67_TEST',target,i,divisible,'seconds',time.monotonic()-start,flush=True)
  if not divisible:break
 report.append({'target':target,'checks':checks})
result={'status':'EXACT_PARTIAL_SPECIALIZED_NUMERATOR_DIVISIBILITY_TEST_NOT_CLOSED_NECESSITY_PROOF','records':report,'seconds':time.monotonic()-start};Path('work/6094_specialized_parent_numerator_cancellation.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],result['seconds'],flush=True)
