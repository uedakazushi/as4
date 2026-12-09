from pathlib import Path
import sys,json,runpy,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();m=runpy.run_path('work/5889_build_double_surface_global_split_model.py');data=json.load(open('work/5910_simple_plane_in_global_and_six.json'));pc=fmpq_mpoly_ctx.get(('k','tau'));k,tau=pc.gens();one=pc.constant(1);allowed=[k,k-1,k+1,tau,tau-4]
def units(p):
 assert p;co,fac=p.factor()
 for f,e in fac:assert f/f.leading_coefficient()in allowed,(str(f),str(p))
 return [{'factor':str(f),'multiplicity':int(e)}for f,e in fac]
D=one;plane=[]
for row in data['original12_plane']:
 rr=[]
 for v in row:
  n,d=fmpq_mpoly(v['n'],pc),fmpq_mpoly(v['d'],pc);D=D//D.gcd(d)*d;rr.append((n,d))
 plane.append(rr)
units(D);cx=fmpq_mpoly_ctx.get(('S','F','W','k','tau'));S,F,W,K,T=cx.gens();z=cx.constant(0)
def embed(p):return cx.from_dict({(0,0,0)+ex:c for ex,c in p.to_dict().items()})
images=[sum((embed(n*(D//d))*v for(n,d),v in zip(row,[S,F,W])),z)for row in plane];selection=[('Q0',0,data['plane_Q15'][0]),('Phi0',15,data['plane_Phi33'][0]),('Phi2',17,data['plane_Phi33'][2]),('Phi6',21,data['plane_Phi33'][6]),('P',30,data['plane_P'])];out=[]
for key,index,text in selection:
 raw=m['pols'][index].compose(*(images+[K,T]));norm=fmpq_mpoly(text,cx);rg={};ng={}
 for p,groups in[(raw,rg),(norm,ng)]:
  for ex,c in p.to_dict().items():groups.setdefault(ex[:3],{})[ex[3:]]=c
 ex=next(e for e in ng if ng[e]);n,d=pc.from_dict(rg.get(ex,{})),pc.from_dict(ng[ex]);g=n.gcd(d);n//=g;d//=g;assert n and d and raw*embed(d)==norm*embed(n);nf,df=units(n),units(d);rec={'key':key,'raw_equals_unit_times_normalized':True,'ratio_numerator':str(n),'ratio_denominator':str(d),'numerator_factors':nf,'denominator_factors':df};out.append(rec);print('PASS_ORIGINAL_PLANE_UNIT_RATIO',key,nf,df,'seconds',time.monotonic()-st,flush=True)
report={'status':'PASS_FRESH_ORIGINAL_SELECTED_PLANE_SOURCES_MATCH_LITERAL_UP_TO_UNITS_ON_FULL_BASE','domain':'k*tau*(k²-1)*(tau-4) unit','plane_common_denominator':str(D),'source_ratios':out,'seconds':time.monotonic()-st};Path('work/5916_original_plane_unit_ratios.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
