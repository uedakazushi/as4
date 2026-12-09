from pathlib import Path
import json,gzip,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly
start=time.monotonic();four=json.load(open('work/6110_global_four_space.json'));two=json.load(open('work/6111_global_two_frame.json'))
pc=fmpq_mpoly_ctx.get(('k',));oldp=fmpq_mpoly_ctx.get(('k','tau'));ctx4=fmpq_mpoly_ctx.get(('z0','z1','z2','z3','k'));ctx2=fmpq_mpoly_ctx.get(('h0','h1','k'));H=list(ctx2.gens()[:2]);K=ctx2.gen(2);zero=ctx2.constant(0)
def embed(p):return ctx2.from_dict({(0,0)+tuple(map(int,e)):c for e,c in p.to_dict().items()})
images=[sum((embed(fmpq_mpoly(t,pc))*h for t,h in zip(row,H)),zero)for row in two['global_two_kernel_matrix']]
for row in two['primitive_two_linear_rows']:assert not sum((embed(fmpq_mpoly(t,pc))*p for t,p in zip(row,images)),zero)
w9=[fmpq_mpoly(t,ctx4).compose(*(images+[K]))for t in four['embedding_w9']]
orig=json.load(open('work/5889_double_surface_conditional_model.json'));wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));top=[fmpq_mpoly(t,wc)for t in orig['restricted12top_scaled']];M=max(int(ex[10])for p in top for ex in p.to_dict());U=[]
for p in top:
 value=zero
 for ex,c in p.to_dict().items():
  assert sum(ex[:9])==1;j=next(j for j in range(9)if ex[j]);value+=c*w9[j]*K**(int(ex[9])+M-int(ex[10]))*(K+1)**(2*int(ex[10]))
 U.append(value)
kap=pc.gen(0);S=kap*(kap*kap-1)*(kap*kap+1)*(kap+2)*(2*kap+1)
def unitcheck(p):
 assert p
 while True:
  g=p.gcd(S)
  if g.total_degree()==0:break
  p//=g
 assert p.total_degree()==0,('NON_S_UNIT_FACTOR',str(p))
unitcheck(fmpq_mpoly(four['original_P_pullback_content'],pc))
for row in four['source_content_removals']:unitcheck(fmpq_mpoly(row['removed_unit'],pc))
gcdcovers=[]
for a in range(2):
 den=[]
 for path in ['work/6112_global_two_memberships.json','work/6114_global_two_cover0.json','work/6114_global_two_cover1.json']:
  witness=json.load(open(path))['identities'][a];assert witness['all35_rows_verified'];den.append(pc.from_dict({(e,):int(c)for e,c in enumerate(witness['denominator_coefficients'])if int(c)}))
 g=den[0].gcd(den[1]).gcd(den[2]);unitcheck(g);gcdcovers.append(str(g))
wp='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz';plane=json.load(gzip.open(wp,'rt'))['plane12'];keys=[4,5,11];identities=[];units=[]
for j,row in enumerate(plane):
 ns=[];ds=[]
 for entry in row:
  n=fmpq_mpoly(entry['n'],oldp);d=fmpq_mpoly(entry['d'],oldp);m=max([int(e[1])for p in[n,d]for e in p.to_dict()]+[0])
  def specialize(p):return sum((c*kap**(int(e[0])+m-int(e[1]))*(kap+1)**(2*int(e[1]))for e,c in p.to_dict().items()),pc.constant(0))
  ns.append(specialize(n));ds.append(specialize(d));unitcheck(ds[-1]);units.append(str(ds[-1]))
 den=ds[0]*ds[1]*ds[2];res=embed(den)*U[j]-sum((embed(n*(den//d))*U[k]for n,d,k in zip(ns,ds,keys)),zero)
 assert not res,('GLOBAL_PLANE_CONTAINMENT_FAILED',j,str(res)[:300]);identities.append({'row':j,'all_binary_coefficients_zero':True});print('PASS_GLOBAL_POLYNOMIAL_PLANE_ROW',j,flush=True)
report={'status':'PASS_CLOSED_SUNIT_GLOBAL_PLANE_REDUCTION_CONDITIONAL_ON_CLOSED_FIVE_LINEAR_NECESSITY','four_to_two_embedding':list(map(str,images)),'w9_two_space_embedding':list(map(str,w9)),'descended_original_top12_two_space_embedding':list(map(str,U)),'all12_plane_containment_identities':identities,'same_global_k_clearer_for_all12_top_coordinates':M,'all_plane_coordinate_denominators_S_units':units,'Pcontent_and_all_source_removed_factors_are_S_units':True,'two_additional_linear_three_frame_denominator_gcds':gcdcovers,'closed_five_linear_necessity_proved':False,'scope':'ALL closed S!=0 if original fiveB necessities hold: global rank5 andrank2 kernel completions, onlyS-unit source/P contents, three native all35-row identities per target haveS-unit gcds, all12 polynomial topcoordinate planeidentities withS-unit denominators. Parent768 then givesNONAS (tau-4=(k-1)^2/k nonzero). FiveB closed originalmembership certificates stillpending. This is NOT yet allclosedAS theorem.','seconds':time.monotonic()-start}
Path('work/6115_global_closed_plane_reduction.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'gcds',gcdcovers,'seconds',report['seconds'],flush=True)
