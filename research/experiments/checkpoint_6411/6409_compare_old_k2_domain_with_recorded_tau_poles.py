from pathlib import Path
import json,gzip,hashlib,time,sys
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();inp=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_generic_three_linear_necessity.json'));ctx=fmpq_mpoly_ctx.get(('k','tau','unused'));univar=fmpq_mpoly_ctx.get(('k',));old=[]
def read_denominator(path):
 with gzip.open(path,'rt')as f:
  buffer=''
  while True:
   block=f.read(65536);assert block;buffer+=block;marker='"common_denominator":';at=buffer.find(marker)
   if at<0:continue
   try:value,end=json.JSONDecoder().raw_decode(buffer[at+len(marker):].lstrip())
   except json.JSONDecodeError:continue
   assert isinstance(value,str);return value
def specialize(p,k):
 dd={}
 for ex,c in p.to_dict().items():assert ex[2]==0;dd[int(ex[1])]=dd.get(int(ex[1]),fmpq(0))+c*k**int(ex[0])
 q=fmpq_poly([dd.get(i,0)for i in range(max(dd,default=-1)+1)]);assert q;return q/q[q.degree()]
for j,path in enumerate(inp['integer_literals']):
 assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==inp['pinned_sha256'][path]
 p=fmpq_mpoly(read_denominator(path),ctx);old.append(specialize(p,fmpq(2)))
 if j==1:old.append(specialize(p,fmpq(1,2)))
domain=fmpq_poly([1])
for q in old:domain=(domain//domain.gcd(q))*q
domain=domain//domain.gcd(domain.derivative());domain/=domain[domain.degree()];tau=fmpq_poly([0,1]);known=[tau,tau-2,tau-4,2*tau-9];removed=[]
for f in known:
 e=0
 while domain.degree()>0 and not domain%f:domain//=f;e+=1
 removed.append(e)
domain/=domain[domain.degree()];common=fmpq_poly([1]);matches=[];total=0;reports=sys.argv[1:];complete=False
for reportpath in reports:
 report=json.load(open(reportpath));poles=list(report['inverted_coefficient_k_polynomials'])
 for u in report['target_unit_scales']:poles.extend([u['coefficient_k_numerator'],u['coefficient_k_denominator']])
 for text in poles:
  p=fmpq_mpoly(text,univar);q=fmpq_poly([p.to_dict().get((i,),0)for i in range(max((e[0]for e in p.to_dict()),default=-1)+1)]);assert q;g=domain.gcd(q);total+=1
  if g.degree()>0:matches.append({'report':reportpath,'pole_degree':q.degree(),'common_factor':str(g),'common_degree':g.degree()});common=(common//common.gcd(g))*g
 complete=report['residual_sources']==0
common/=common[common.degree()]
out={'status':'EXACT_OLD_OPEN_TAU_DOMAIN_AND_NEW_RECORDED_POLE_GCD_ANALYSIS_NOT_YET_COMPLETE_ORIGINAL_PROOF','old_D_specialization_degrees':[p.degree()for p in old],'old_remaining_squarefree_domain_degree':domain.degree(),'old_remaining_squarefree_domain_coefficients':list(map(str,domain.coeffs())),'known_tau_factor_powers_removed_after_squarefree':removed,'new_reports':reports,'poles_checked':total,'common_bad_degree_outside_known_S':common.degree(),'common_bad_coefficients':list(map(str,common.coeffs())),'matches':matches,'last_new_source_module_eliminated':complete,'old_chart_basis_units':'At original k=2 and reflected k=1/2, s=xy=10, q=x^3=32 or125/4, tau unit. Original J identities P(y,x,T,Jv)=P(x,y,T,v), L2(y,x,T,Jv)=L0/2 are polynomial; no new tau inverses.','scope':'Univariate tau gcd closed-cover criterion applies only AFTER actual new three target zero identities, source/normalizer binding, exact replay/negative checks. Source elimination alone is not checked as a target identity here.','seconds':time.monotonic()-st};Path('work/6409_old_new_tau_domain_gcd.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k not in ['old_remaining_squarefree_domain_coefficients','common_bad_coefficients','matches']},flush=True)
