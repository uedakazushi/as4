from pathlib import Path
import json,sys,contextlib,time,itertools
import sympy as S
from flint import nmod_poly
src=Path('work/5357_K_generic_filtration.py').read_text();exec(src[:src.index("ref=json.load")])
from finite_split_fiber_product import Product
from apolar_finite_filtration_basis_trace import NonUnitPivotError

def smod(c,p):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def ev(v,h,roots,p):
 if isinstance(v,GaussianMultivariateFraction):
  f=lambda q:sum(smod(c,p)*pow(h,int(ex[0]),p)for ex,c in q.to_dict().items())%p
  return(f(v.real)+roots[0]*f(v.imag))*pow(f(v.den),-1,p)%p
 return(ev(v.a,h,roots[:-1],p)+roots[-1]*ev(v.b,h,roots[:-1],p))%p
sq=Q.square
found=None
for prime in S.primerange(97,30000):
 if prime%24!=1:continue
 pol=nmod_poly([2,0,0,-8,0,0,24,0,0,8,0,0,1],int(prime))
 roots_h=[(-int(f[0])*pow(int(f[1]),-1,int(prime)))%int(prime)for f,n in pol.factor()[1]if f.degree()==1]
 for h0 in roots_h:
  es=[]
  for im0 in map(int,S.sqrt_mod(-1,int(prime),all_roots=True)):
   for rm0 in map(int,S.sqrt_mod(2,int(prime),all_roots=True)):
    qs=S.sqrt_mod(ev(sq,h0,[im0,rm0],int(prime)),int(prime),all_roots=True)
    if not qs:break
    for qm0 in map(int,qs):es.append([im0,rm0,qm0])
  if len(es)==8:found=(int(prime),h0,es);break
 if found:break
assert found
p0,h0,embeddings=found;print('COMPLETE_SPLIT_EMBEDDINGS',p0,h0,embeddings,flush=True)
field=Product(p0,8);image=lambda v:field.vec([ev(v,h0,e,p0)for e in embeddings]);ref=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_filtration.json'));Ppoints=[[image(v)for v in row]for row in points];spaces={int(j):[Ppoints[k]for k in ids]for j,ids in ref['ideal_point_subsets'].items()};table={int(j):tuple(v)for j,v in ref['filtration'].items()}
def unit(nn):
 if not nn:raise NonUnitPivotError('full norm vanishes at quartic split fiber')
try:
 result=certify([image(Q(v))for v in W],field,lambda v:v.v[0],p0,spaces,Ppoints,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True)
 norms=result.pop('pivot_norms');original=json.load(open('work/5357_K_generic_filtration.json'));assert result['basis_trace']==original['finite_filtration']['basis_trace'];assert len(norms)==197 and all(norms)
 report={'status':'PASS_COMPLETE_QUARTIC_SZERO_K_LOCAL_197_UNIT_NORM_COVER','parameter_factor_h':[2,0,0,-8,0,0,24,0,0,8,0,0,1],'prime':p0,'h_root':h0,'all_split_embeddings':embeddings,'finite_filtration':result,'full_norm_unit_values':norms,'generic_rank_trace_agrees':True,'seconds':time.monotonic()-st};Path('work/5364_K_quartic_local_unit_cover.json').write_text(json.dumps(report,indent=2)+'\n');print('LOCAL_COVER_PASS',time.monotonic()-st,flush=True)
except Exception:
 import traceback;traceback.print_exc();raise
