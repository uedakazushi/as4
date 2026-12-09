from pathlib import Path
import sys,time,json,itertools
sys.path.insert(0,'code')
from flint import fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_K_deformation_Z2_all_closed import build_gaussian_K_point_model
st=time.monotonic();m=build_gaussian_K_point_model('.');F,Q,W,points,coordinate_data=[m[n]for n in ['F','Q','W','points','coordinate_data']];ctx=F.context
literal=json.load(open('work/5532_K_deformation_alternate_minors.json'));norms=[GaussianMultivariateFraction(F,fmpq_mpoly(a,ctx),fmpq_mpoly(b,ctx),fmpq_mpoly(c,ctx),False)for a,b,c in literal['norms']];assert len(norms)==189
polys={}
def put(pp):
 if pp and pp.degrees()!=(0,0):polys[str(pp)]=pp
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):put(v.den)
 else:walk(v.a);walk(v.b)
for v in W+[v for pt in points for v in pt]+[Q.square]:walk(v)
for rows in coordinate_data['representatives'].values():
 for row in rows:
  for v in row.values():walk(v)
for nn in norms+[Q.square]:
 walk(nn);put(nn.real*nn.real+nn.imag*nn.imag)
facts={}
for pp in polys.values():
 co,fs=pp.factor();back=ctx.constant(co)
 for f,e in fs:
  back*=f**e
  if f.degrees()!=(0,0):f=f/f.leading_coefficient();facts[str(f)]=f
 assert back==pp
old=json.load(open('work/5529_K_deformation_four_patch_factor_cover.json'));u,k=ctx.gens();vertical=[k*k+1,k*k+4,k*k+2*k+2,k*k-2*k+2,k*k-4*k+2];allowed=set(old['allowed_factors'])|{str(f/f.leading_coefficient())for f in vertical};bad1=[s for s in old['models'][0]['bad_factors']if s not in allowed];bad2=[s for s in facts if s not in allowed]
models=[]
for x in old['models']:models.append({'name':x['name'],'bad_factors':[s for s in x['bad_factors']if s not in allowed]})
models.append({'name':'alternate_minors','bad_factors':bad2});common=set.intersection(*[set(x['bad_factors'])for x in models]);assert not common
coverage=[]
for f in bad1:
 j=next(j for j in range(1,5)if f not in models[j]['bad_factors']);coverage.append({'f':f,'alternate_model':j,'g_factors':models[j]['bad_factors']})
out={'status':'EXACT_SECOND_LOCALIZATION_AND_NO_COMMON_NONVERTICAL_COMPONENT','D2_factors':list(facts),'allowed_factors_with_closed_vertical_parents':sorted(allowed),'models':models,'coverage':coverage,'pair_count':sum(len(c['g_factors'])for c in coverage),'seconds':time.monotonic()-st};Path('work/5570_K_surface_second_localization.json').write_text(json.dumps(out,indent=2)+'\n');print('SURFACE_COVER',len(facts),[len(x['bad_factors'])for x in models],len(coverage),out['pair_count'],time.monotonic()-st,flush=True)
