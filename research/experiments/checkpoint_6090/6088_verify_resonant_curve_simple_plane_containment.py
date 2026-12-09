from pathlib import Path
import json,gzip,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
start=time.monotonic();four=json.load(open('work/6086_resonant_curve_four_space.json'));more=json.load(open('work/6087_native_further_linear_memberships.json'));assert more['status']=='PASS_NATIVE_TWO_FURTHER_P_LINEAR_NECESSITIES_ON_PROVED_FOUR_SPACE';pc=fmpq_mpoly_ctx.get(('k',));oldp=fmpq_mpoly_ctx.get(('k','tau'));ctx4=fmpq_mpoly_ctx.get(('z0','z1','z2','z3','k'));ctx2=fmpq_mpoly_ctx.get(('h0','h1','k'));H=list(ctx2.gens()[:2]);K=ctx2.gen(2);zero=ctx2.constant(0)
def embed(p):return ctx2.from_dict({(0,0)+tuple(map(int,e)):c for e,c in p.to_dict().items()})
coeff=[]
for text in more['linear_forms']:
 row=[pc.constant(0)for _ in range(4)]
 for ex,c in fmpq_mpoly(text,ctx4).to_dict().items():assert sum(ex[:4])==1;j=next(j for j in range(4)if ex[j]);row[j]+=pc.from_dict({(int(ex[4]),):c})
 coeff.append(row)
piv=[1,0];free=[2,3];kap=pc.gen(0);expected=4*(kap+1)**2*(kap*kap+1)*(7*kap*kap+2*kap-3);assert coeff[0][1]==expected and coeff[1][0]==expected;assert not coeff[0][0]and not coeff[1][1];D=pc.constant(1)
for row,p in zip(coeff,piv):assert row[p];D=D//D.gcd(row[p])*row[p]
images=[None]*4
for f,h in zip(free,H):images[f]=embed(D)*h
for row,p in zip(coeff,piv):images[p]=-sum((embed(row[f]*(D//row[p]))*h for f,h in zip(free,H)),zero)
assert all(not fmpq_mpoly(t,ctx4).compose(*(images+[K]))for t in more['linear_forms']);w9=[fmpq_mpoly(t,ctx4).compose(*(images+[K]))for t in four['embedding_w9']];orig=json.load(open('work/5889_double_surface_conditional_model.json'));wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));top=[fmpq_mpoly(t,wc)for t in orig['restricted12top_scaled']];M=max(int(ex[10])for p in top for ex in p.to_dict());global_k_clearer=M;U=[]
for p in top:
 val=zero
 for ex,c in p.to_dict().items():assert sum(ex[:9])==1;j=next(j for j in range(9)if ex[j]);val+=c*w9[j]*K**(int(ex[9])+M-int(ex[10]))*(K+1)**(2*int(ex[10]))
 U.append(val)
wp='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_double_cubic_simple_marked_plane_all_closed_exclusion_witness.json.gz';plane=json.load(gzip.open(wp,'rt'))['plane12'];keys=[4,5,11];identities=[]
for j,row in enumerate(plane):
 ns=[];ds=[]
 for entry in row:
  n=fmpq_mpoly(entry['n'],oldp);d=fmpq_mpoly(entry['d'],oldp);M=max([int(e[1])for p in[n,d]for e in p.to_dict()]+[0])
  def specialize(p):return sum((c*pc.gen(0)**(int(e[0])+M-int(e[1]))*(pc.gen(0)+1)**(2*int(e[1]))for e,c in p.to_dict().items()),pc.constant(0))
  ns.append(specialize(n));ds.append(specialize(d));assert ds[-1]
 den=ds[0]*ds[1]*ds[2];res=embed(den)*U[j]-sum((embed(n*(den//d))*U[k]for n,d,k in zip(ns,ds,keys)),zero)
 assert not res,('SIMPLE_PLANE_CONTAINMENT_FAILED',j,str(res)[:300]);identities.append({'row':j,'all_binary_coefficients_zero':True});print('PASS_NATIVE_SIMPLE_PLANE_ROW',j,flush=True)
report={'status':'PASS_NATIVE_GENERIC_RESONANT_DOUBLE_ORIGINAL_CANDIDATES_LIE_IN_SIMPLE_MARKED_PLANE','curve':'tau=(k+1)^2/k','coefficient_field':'QQ(k)','four_to_two_embedding':list(map(str,images)),'w9_two_space_embedding':list(map(str,w9)),'descended_original_top12_two_space_embedding':list(map(str,U)),'all12_plane_containment_identities':identities,'same_global_k_clearer_for_all12_top_coordinates':global_k_clearer,'simple_marked_plane_witness':wp,'scope':'CombiningalreadyprovedoriginalconstructionL/fivePflinears/twofurtherlinears, alloriginalPunitrank6candidatepointsinthiscurvefunctionfield lieinparent768 plane. Parent768 NONAS applies; noallclosedcurveclaim.','seconds':time.monotonic()-start};Path('work/6088_resonant_curve_simple_plane_containment.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
