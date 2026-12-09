from pathlib import Path
import json,time,math,gzip,itertools,functools
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();s=json.load(open('work/6218_tau2_nine_univariate_source.json'));global_source=json.load(open('work/6207_tau2_univariate_source.json'));meta=json.load(open('work/6230_tau2_nine_membership_matrix.json'));positive=json.load(open('work/6231_tau2_nine_integer_positive.json'));negative=json.load(open('work/6232_tau2_nine_actual_negative_control.json'));assert positive['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'and negative['source_sha256']==meta['binary_sha256']
assert (positive['source_functions_per_target'],positive['targets'],positive['all_rows_checked'])==(474,3,495)
free=meta['free_Pw_indices'];dep=meta['dependent_Pw_indices'];assert free==list(range(6))and dep==[6,7,8]
pc=fmpq_mpoly_ctx.get(('k','tau','unused'));old=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(9))+('k',));ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(6))+('k',));k=ctx.gens()[-1];H=ctx.gens()[:6];zero=ctx.constant(0);one=ctx.constant(1)
def parse(t):
 p=fmpq_mpoly(t,pc);assert all(e[1:]==(0,0)for e in p.monoms());d={int(e[0]):c for e,c in p.to_dict().items()};return fmpq_poly([d.get(j,0)for j in range(max(d,default=-1)+1)])
def emb(p,c=ctx):return c.from_dict({(0,)*(len(c.gens())-1)+(j,):v for j,v in enumerate(p.coeffs())if v})
Ds=[];co=[];K=fmpq_poly([1])
for a,j in enumerate(dep):
 obj=json.load(gzip.open('work/6231_tau2_nine_integer_positive.target'+str(a)+'.literal.json.gz','rt'));assert obj['target_key']==3000+j;D=parse(obj['common_denominator']);N=obj['cleared_residual_source_numerators'];assert D and len(N)==474;Ds.append(D);row=[]
 for text in N[-6:]:
  p=parse(text);g=p.gcd(D);p//=g;d=D//g;lead=d.leading_coefficient();p/=lead;d/=lead;row.append((p,d));K=K//K.gcd(d)*d
 co.append(row)
images=[emb(K)*h for h in H]
for row in co:images.append(sum((emb(n*(K//d))*h for (n,d),h in zip(row,H)),zero))
for a,j in enumerate(dep):assert not (emb(K)*images[j]-sum((emb(n*(K//d))*images[b]for b,(n,d)in zip(free,co[a])),zero))
top=[fmpq_mpoly(t,old).compose(*images,k)for t in s['original12_scaled_full_kernel_images']]
original=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k',));oldk=old.gens()[-1];initial_images=[fmpq_mpoly(t,old)for t in s['original12_scaled_full_kernel_images']];CG9=fmpq_poly(list(map(fmpq,s['common_C_parameter_content'])));rawC=[[zero]*12 for _ in range(12)]
for text,(a,b)in zip(global_source['congruence_C_upper'],itertools.combinations(range(12),2)):
 p=fmpq_mpoly(text,original).compose(*initial_images,oldk)//emb(CG9,old);q=p.compose(*images,k);rawC[a][b]=q;rawC[b][a]=-q
def content(p):
 d={}
 for ex,c in p.to_dict().items():d.setdefault(tuple(ex[:-1]),{})[int(ex[-1])]=c
 g=fmpq_poly([])
 for dd in d.values():
  g=g.gcd(fmpq_poly([dd.get(j,0)for j in range(max(dd)+1)]))
  if g.degree()==0:break
 return g
normalizers=K
for D in Ds:normalizers=normalizers//normalizers.gcd(D)*D
CG=fmpq_poly([])
for a,b in itertools.combinations(range(12),2):
 CG=CG.gcd(content(rawC[a][b]))
 if CG.degree()==0:break
assert CG;normalizers=normalizers//normalizers.gcd(CG)*CG;C=[[p//emb(CG)for p in row]for row in rawC];contents=[]
def primitive(p,label):
 global normalizers
 if not p:contents.append({'label':label,'zero':True});return p
 g=content(p);assert g;normalizers=normalizers//normalizers.gcd(g)*g;p//=emb(g);D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=D;cc=math.gcd(*(abs(int(c))for c in p.to_dict().values()));p/=cc;contents.append({'label':label,'parameter_content':list(map(str,g.coeffs())),'cleared_QQ_denominator':str(D),'integer_content':str(cc),'zero':False});return p
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
Q=[primitive(fmpq_mpoly(t,old).compose(*images,k),'Q'+str(j))for j,t in enumerate(s['quadrics'])];Phi=[]
for j,ix in enumerate(itertools.combinations(range(12),8)):
 Phi.append(primitive(pf(ix),'Phi'+str(j)))
 if j%100==0:print('EXACT_SIX_ORIGINAL_PF_PULLBACK',j,'seconds',time.monotonic()-st,flush=True)
P=primitive(pf(tuple(range(6))),'P');assert P
fixed=json.load(open('work/6234_tau2_k2_six_model.json'));qc=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(6)));ev=list(qc.gens())+[qc.constant(2)];checks=[];skipped=[]
for j,(p,text)in enumerate(zip(Q+Phi+[P],fixed['quadrics']+fixed['original_all495_Pf8']+[fixed['P']])):
 a=p.compose(*ev);b=fmpq_mpoly(text,qc)
 if a and b:
  e=next(iter(b.to_dict()));c=a.to_dict().get(e,0)/b.to_dict()[e];assert c and a==c*b,('SIX_FIXED_FIBRE_MISMATCH',j);checks.append(j)
 elif a==b:checks.append(j)
 else:
  rec=contents[j];assert not rec.get('zero',False)and not fmpq_poly(list(map(fmpq,rec['parameter_content'])))(2),('UNEXPLAINED_SIX_MISMATCH',j);skipped.append(j)
rad=normalizers//normalizers.gcd(normalizers.derivative());rad/=rad.leading_coefficient()
out={'status':'PASS_ORIGINAL_TAU2_THREE_MORE_ALL495_POLYNOMIAL_NECESSITIES_AND_FULL_SIX_KERNEL_SOURCE_ON_EXPLICIT_UNIT_DOMAIN','coefficient_base':'QQ[k,k^-1],tau2 plusallrecordedunitfactors','nine_to_six_kernel_denominator':list(map(str,K.coeffs())),'nine_to_six_kernel_images':list(map(str,images)),'three_new_integer_identity_denominators':[list(map(str,D.coeffs()))for D in Ds],'original12_scaled_full_kernel_images':list(map(str,top)),'common_C_parameter_content':list(map(str,CG.coeffs())),'congruence_C_upper':[str(C[a][b])for a,b in itertools.combinations(range(12),2)],'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'removed_parameter_contents_REQUIRE_UNIT':contents,'new_D_K_and_content_union_radical':list(map(str,rad.coeffs())),'new_D_K_content_union_factors':[{'coefficients':list(map(str,f.coeffs())),'multiplicity':int(e)}for f,e in rad.factor()[1]],'old_initial_necessity_domain_radical':s['initial_necessity_domain_radical'],'old_nine_content_domain_radical':s['all_removed_content_union_radical'],'k2_fixed_source_exact_proportional_checks':len(checks),'k2_skipped_only_explicit_content_zero':skipped,'scope':'New3PLconditions provennativeALL495rows,free6PwLEFT,full6kernelunitdepI3. SourceC/Pf495regeneratedafterpullback; everyparameterdivisionaddedtobaseunitdomain. Noentireτ2candidateclassification/ASabsence. Nextoneadditionalconditionto5spaceexpectedfromfixedκ2pilot butnotassumed.','seconds':time.monotonic()-st}
Path('work/6233_tau2_six_univariate_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'seconds',out['seconds'],flush=True)
