from pathlib import Path
import json,time,sys,sympy as s,itertools
from flint import fmpq_mpoly
sys.path.insert(0,'code')
from scalar_quarter_native_pfaffians import native_pfaffians
start=time.monotonic();xi,eta=s.symbols('xi eta',real=True);d=json.loads(Path('work/2885_reduced_nonzero_kernel.json').read_text());N=s.Matrix([[s.sympify(c,locals={'xi':xi,'eta':eta})for c in row]for row in d['canonical_kernel']]);nn=native_pfaffians(N,(xi,eta),(eta,));ctx=nn['context'];g=ctx.gens();polys=[p for ix,p in nn['sources']];zero=[];groups={};factor_records=[];equations=[];seen=set()
def cdegree(p):return int(max(sum(m[:12])for m in p.to_dict()))
for i,p in enumerate(polys):
 z=ctx.from_dict({m:c for m,c in p.to_dict().items()if m[11]==0});zero.append(z);co,ff=z.factor();degrees=[cdegree(f)for f,e in ff for k in range(e)];factor_records.append({'index':i,'factors':[[str(f),int(e),cdegree(f)]for f,e in ff]})
 for f,e in ff:
  if cdegree(f)!=1:continue
  div=z//f
  # Remove ALL purely parameter irreducibles from the common cubic hash. No
  # parameter is inverted in the ensuing polynomial syzygy coefficients.
  for a,ep in ff:
   if cdegree(a)==0:div=div//a**ep
  assert cdegree(div)==3;div=div/div.leading_coefficient();key=str(div)
  if key in groups:
   j=groups[key];common=div;li=zero[i]//common;lj=zero[j]//common;assert li*zero[j]==lj*zero[i]
   lift=lj*polys[i]-li*polys[j]
   if not lift:continue
   sv=int(min(m[11]for m in lift.to_dict()));assert sv>=1;lift=lift//g[11]**sv;ep=int(min(m[-1]for m in lift.to_dict()));lift=lift//g[-1]**ep;lc=lift.leading_coefficient();lift=lift/lc
   if str(lift)in seen:continue
   seen.add(str(lift));record={'Pf_indices':[i,j],'common_cubic_factor':str(common),'coeff_i':str(lj),'coeff_j':str(-li),'u11_valuation':sv,'removed_eta_power':ep,'removed_rational_leading_coefficient':str(lc),'divided_equation':str(lift),'compact_degree':cdegree(lift)};equations.append(record);print('TWO_TERM_LINEAR_ZERO_PF_SYZYGY_LIFT',len(equations),i,j,sv,cdegree(lift),len(lift),time.monotonic()-start,flush=True)
  else:groups[key]=i
 if i%25==0:print('ZERO_PF_NATIVE_FACTORED',i,degrees,time.monotonic()-start,flush=True)
 Path('work/2925_zero_Pf_factor_linear_syzygies.json').write_text(json.dumps({'status':'PARTIAL_EXACT_QQ_FACTORED_ZERO_PF_LINEAR_SYZYGY_LIFTS','factored_sources':i+1,'factor_records':factor_records,'common_cubic_groups':len(groups),'nonzero_chart_equations':equations,'seconds':time.monotonic()-start},indent=2)+'\n')
print('ALL_ZERO_PF_FACTORED_LINEAR_SYZYGIES_COMPLETE',len(equations),time.monotonic()-start,flush=True)
