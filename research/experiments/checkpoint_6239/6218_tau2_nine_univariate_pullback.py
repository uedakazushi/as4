from pathlib import Path
import json,time,math,functools,itertools
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();s=json.load(open('work/6207_tau2_univariate_source.json'));kernel=json.load(open('work/6217_tau2_initial_nine_univariate_kernel.json'));positive=json.load(open('work/6209_tau2_initial_integer_positive.json'));negative=json.load(open('work/6212_tau2_initial_actual_negative_control.json'))
assert positive['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and negative['source_sha256']=='387a488deea374cf8ceba86ccbcc6da5d811b1cb5593cd9bd6fc8642a6a1b821'
assert kernel['status']=='PASS_ORIGINAL_TAU2_FIRST_THREE_ALL1360_UNIVARIATE_NECESSITIES_AND_FULL_NINE_KERNEL_ON_DISPLAYED_CLOSED_OPEN_BASE'
old=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k',));ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(9))+('k',));k=ctx.gens()[-1];zero=ctx.constant(0);one=ctx.constant(1);images=[fmpq_mpoly(t,ctx)for t in kernel['original12_scaled_full_kernel_images']];rawC=[[zero]*12 for _ in range(12)]
for text,(a,b)in zip(s['congruence_C_upper'],itertools.combinations(range(12),2)):rawC[a][b]=fmpq_mpoly(text,old).compose(*images,k);rawC[b][a]=-rawC[a][b]
def parameter_content(p):
 groups={}
 for ex,c in p.to_dict().items():groups.setdefault(tuple(map(int,ex[:-1])),{})[int(ex[-1])]=c
 g=fmpq_poly([])
 for d in groups.values():
  q=fmpq_poly([d.get(j,0)for j in range(max(d)+1)]);g=g.gcd(q)
  if g.degree()==0:break
 return g
def embed(p):return ctx.from_dict({(0,)*9+(j,):c for j,c in enumerate(p.coeffs())if c})
contents=[];normalizers=fmpq_poly([1])
def primitive(p,label):
 global normalizers
 if not p:contents.append({'label':label,'zero':True});return p
 g=parameter_content(p);assert g;normalizers=normalizers//normalizers.gcd(g)*g
 p//=embed(g);D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=D;content=math.gcd(*(abs(int(c))for c in p.to_dict().values()));p/=content;contents.append({'label':label,'parameter_content':list(map(str,g.coeffs())),'QQ_cleared_denominator':str(D),'integer_content':str(content),'zero':False});return p
# Common parameter content of C can be removed only on its explicitly recorded unit domain.
CG=fmpq_poly([])
for a,b in itertools.combinations(range(12),2):
 CG=CG.gcd(parameter_content(rawC[a][b]))
 if CG.degree()==0:break
assert CG
normalizers=normalizers//normalizers.gcd(CG)*CG
C=[[p//embed(CG)for p in row]for row in rawC]
print('EXACT_NINE_PULLBACK_C_SOURCE','common_C_content_degree',CG.degree(),'max_entry_terms',max(len(p)for row in C for p in row),'seconds',time.monotonic()-st,flush=True)
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Q=[primitive(fmpq_mpoly(t,old).compose(*images,k),'Q'+str(j))for j,t in enumerate(s['quadrics'])]
Phi=[]
for j,ix in enumerate(itertools.combinations(range(12),8)):
 Phi.append(primitive(pf(ix),'Phi'+str(j)))
 if j%100==0:print('EXACT_NINE_ALL_ORIGINAL_PF_PULLBACK',j,'seconds',time.monotonic()-st,flush=True)
P=primitive(pf(tuple(range(6))),'P');assert P
fixed=json.load(open('work/6210_tau2_k2_nine_model.json'));qc=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(9)));evimages=list(qc.gens())+[qc.constant(2)];checks=[];skipped=[]
for j,(p,text)in enumerate(zip(Q+Phi+[P],fixed['quadrics']+fixed['original_all495_Pf8']+[fixed['P']])):
 a=p.compose(*evimages);b=fmpq_mpoly(text,qc)
 if a and b:
  e=next(iter(b.to_dict()));co=a.to_dict().get(e,0)/b.to_dict()[e];assert co and a==co*b,('NINE_FIXED_FIBRE_SOURCE_MISMATCH',j);checks.append(j)
 elif a==b:checks.append(j)
 else:
  # A source with parameter-content zero at k2 cannot be compared after dividing there.
  rec=contents[j];assert not rec.get('zero',False)and not fmpq_poly(list(map(fmpq,rec['parameter_content'])))(2),('UNEXPLAINED_FIXED_SOURCE_MISMATCH',j);skipped.append(j)
rad=normalizers//normalizers.gcd(normalizers.derivative());rad/=rad.leading_coefficient()
out={'status':'PASS_ORIGINAL_TAU2_FULL_NINE_KERNEL_PULLBACK_ALL495_WITH_EXPLICIT_PARAMETER_CONTENT_UNIT_DOMAIN','coefficient_base':'QQ[k,k^-1],tau2','original12_scaled_full_kernel_images':list(map(str,images)),'initial_kernel_denominator':kernel['common_nine_kernel_denominator'],'initial_necessity_domain_radical':kernel['native_denominator_union_radical'],'common_C_parameter_content':list(map(str,CG.coeffs())),'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'removed_parameter_contents_REQUIRE_UNIT':contents,'all_removed_content_union_radical':list(map(str,rad.coeffs())),'removed_content_union_factors':[{'coefficients':list(map(str,f.coeffs())),'multiplicity':int(e)}for f,e in rad.factor()[1]],'k2_fixed_source_exact_proportional_checks':len(checks),'k2_comparison_skipped_only_at_explicit_content_zero_sources':skipped,'scope':'Full9kernel necessary oninitialD/Kunitdomain. OriginalCpullback recomputedALL495Pf natively; allparametercontents removedONLYwith explicitunitfactors addedtobase. OriginalPunit equivalentonκ/CG/Pcontentunitbase. Furtherlinearnecessities/candidateexhaustion/entireτ2ASabsencepending.','seconds':time.monotonic()-st}
Path('work/6218_tau2_nine_univariate_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'normalizers',out['removed_content_union_factors'],'seconds',out['seconds'],flush=True)
