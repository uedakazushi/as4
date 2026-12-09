from pathlib import Path
import json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();text=Path('work/5889_build_double_surface_global_split_model.py').read_text();ns={'__name__':'closed_kernel_chart_audit'};exec(compile(text.split(';ks,ts=')[0],'5889_unconditional_prefix','exec'),ns)
pc=fmpq_mpoly_ctx.get(('k','tau'));A=[]
for p in ns['lines']:
 row=[pc.constant(0)for _ in range(12)]
 for ex,c in p.to_dict().items():
  assert sum(ex[:12])==1;j=next(j for j in range(12)if ex[j]);row[j]+=pc.from_dict({tuple(map(int,ex[12:])):c})
 A.append(row)
for row in A:row[7]-=2*row[0]
cols=[7,2,10];m=[[row[j]for j in cols]for row in A]
det=m[0][0]*(m[1][1]*m[2][2]-m[1][2]*m[2][1])-m[0][1]*(m[1][0]*m[2][2]-m[1][2]*m[2][0])+m[0][2]*(m[1][0]*m[2][1]-m[1][1]*m[2][0]);assert det
cp=fmpq_mpoly_ctx.get(('k',));k=cp.gen(0);M=max(e[1]for e in det.to_dict());d=sum((c*k**(int(e[0])+M-int(e[1]))*(k+1)**(2*int(e[1]))for e,c in det.to_dict().items()),cp.constant(0));assert d;unitS=k*(k*k-1)*(k*k+1)*(k+2)*(2*k+1);rest=d
while True:
 g=rest.gcd(unitS)
 if g.total_degree()==0:break
 rest//=g
assert rest.total_degree()==0,('THREE_LINEAR_RANK_MINOR_HAS_NON_S_FACTOR',str(rest))
model=json.load(open('work/5889_double_surface_conditional_model.json'));wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));images=[fmpq_mpoly(t,wc)for t in model['restricted12top_scaled']];gens=list(wc.gens());zero=wc.constant(0);kap=gens[9]
for p in ns['lines']:assert not p.compose(*(images+gens[9:]))
adjusted=list(images);adjusted[0]+=2*adjusted[7]
for i,j in enumerate(model['free']):assert adjusted[j]==kap*gens[i]
assert model['embedding_common_denominator']=='k'
report={'status':'PASS_CLOSED_SUNIT_THREE_LINEAR_KERNEL_CHART_COMPLETE','shear':'original_z0=sheared_z0-2*sheared_z7','dependent_columns':cols,'minor_before_curve_specialization':str(det),'curve_minor_common_k_clearer':int(M),'curve_minor':str(d),'curve_minor_is_S_unit':True,'all_three_original_L_compose_zero':True,'all_nine_sheared_free_coordinates_are_k_times_w':True,'kernel_common_denominator':'k','scope':'At EVERY closed S!=0, threeL rank3 bypositiveSunitminor and entire9dimensionalkernel equals5889embedding, inversefreeprojection onlyk^-1 andfixedshear. No hidden generic rank assumption in first3Lquotient.','seconds':time.monotonic()-start}
Path('work/6127_closed_three_linear_kernel_chart.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
