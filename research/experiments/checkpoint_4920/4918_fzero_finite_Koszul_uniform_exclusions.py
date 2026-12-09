from pathlib import Path
import json,time
from flint import fmpq,fmpq_poly,fmpq_mpoly,fmpq_mpoly_ctx
st=time.monotonic();record=json.loads(Path('work/4916_resonant_fzero_finite_Koszul_verified.json').read_text());ctx=fmpq_mpoly_ctx.get(('h',));polys={};old=json.loads(Path('work/4914_fzero_uniform_localization_inventory_verified.json').read_text());factors={tuple(g):fmpq_poly(list(map(fmpq,g)))for g in old['factors']}
def pol(s):return fmpq_mpoly(s,ctx)
def put(p):
 assert p;polys[str(p)]=p

def walk(v):
 if isinstance(v,dict):put(pol(v['den']))
 else:
  for w in v:walk(w)
for row in record['points']:
 for v in row:walk(v)
for v in record['full_pivot_norms']:
 assert isinstance(v,dict);put(pol(v['den']));put(pol(v['real'])**2+pol(v['imag'])**2)
for p in polys.values():
 d=p.to_dict();deg=max(e[0]for e in d);f=fmpq_poly([d.get((j,),0)for j in range(deg+1)])
 for g,m in f.factor()[1]:
  if g.degree()>0:g=g/g.leading_coefficient();factors[tuple(map(str,g.coeffs()))]=g
D=fmpq_poly([1])
for k in sorted(factors,key=lambda k:(len(k),k)):D*=factors[k]
assert D.gcd(D.derivative()).degree()==0
print('FINITE_KOSZUL_UNIFORM_EXCLUSION',len(factors),'factors','degree',D.degree(),'197norms',len(record['full_pivot_norms']),time.monotonic()-st,flush=True)
for g in sorted(factors.values(),key=lambda p:(p.degree(),str(p))):print(g.degree(),str(g),flush=True)
report={'status':'PASS_EXACT_FINITE_LOCALIZATION_FOR_RESONANT_FZERO_FAMILY_FINITE_KOSZUL_FILTRATION','norm_count':record['norm_count'],'factors':[list(k)for k in sorted(factors,key=lambda k:(len(k),k))],'factor_count':len(factors),'squarefree_degree':D.degree(),'D_coefficients':list(map(str,D.coeffs())),'all_nonzero_norm_numerators_and_all_point_original_coordinate_tensor_denominators_supported':True,'uniform_closed_AS_conclusion_requires_written_localized_finite_filtration_argument':True,'exceptional_roots_not_classified':True,'seconds':time.monotonic()-st};Path('work/4918_fzero_finite_Koszul_uniform_exclusions_verified.json').write_text(json.dumps(report,indent=2)+'\n')
