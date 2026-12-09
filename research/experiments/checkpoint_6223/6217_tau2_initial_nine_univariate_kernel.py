from pathlib import Path
import json,gzip,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();pos='work/6209_tau2_initial_integer_positive';report=json.load(open(pos+'.json'));meta=json.load(open('work/6208_tau2_univariate_matrix.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
assert (report['source_functions_per_target'],report['targets'],report['all_rows_checked'])==(1135,3,1360);free=meta['free_Pw_indices'];dep=meta['dependent_Pw_indices'];assert free==list(range(9))and dep==[9,10,11]
pc=fmpq_mpoly_ctx.get(('k','tau','unused'));nc=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(9))+('k',));H=nc.gens()[:9]
def parse(text):
 p=fmpq_mpoly(text,pc);assert all(e[1:]==(0,0)for e in p.monoms());d={int(e[0]):c for e,c in p.to_dict().items()};return fmpq_poly([d.get(j,0)for j in range(max(d,default=-1)+1)])
def emb(p):return nc.from_dict({(0,)*9+(j,):c for j,c in enumerate(p.coeffs())if c})
Ds=[];co=[];K=fmpq_poly([1])
for a,j in enumerate(dep):
 obj=json.load(gzip.open(pos+'.target'+str(a)+'.literal.json.gz','rt'));assert obj['target_key']==3000+j;D=parse(obj['common_denominator']);N=obj['cleared_residual_source_numerators'];assert D and len(N)==1135;Ds.append(D);row=[]
 for text in N[-9:]:
  n=parse(text);g=n.gcd(D);n//=g;d=D//g;lead=d.leading_coefficient();n/=lead;d/=lead;row.append((n,d));K=K//K.gcd(d)*d
 co.append(row)
images=[emb(K)*h for h in H]
for row in co:images.append(sum((emb(n*(K//d))*h for (n,d),h in zip(row,H)),nc.constant(0)))
for j,row in zip(dep,co):assert not (emb(K)*images[j]-sum((emb(n*(K//d))*images[b]for b,(n,d)in zip(free,row)),nc.constant(0)))
unit,factors=K.factor();prod=fmpq_poly([unit])
for f,e in factors:prod*=f**int(e)
assert prod==K
union=K
for D in Ds:union=union//union.gcd(D)*D
rad=union//union.gcd(union.derivative());rad/=rad.leading_coefficient()
out={'status':'PASS_ORIGINAL_TAU2_FIRST_THREE_ALL1360_UNIVARIATE_NECESSITIES_AND_FULL_NINE_KERNEL_ON_DISPLAYED_CLOSED_OPEN_BASE','coefficient_base':'QQ[k,k^-1],tau2','free_original_coordinate_indices':free,'dependent_original_coordinate_indices':dep,'integer_identity_denominators':[list(map(str,D.coeffs()))for D in Ds],'coefficient_rational_functions':[[{'n':list(map(str,n.coeffs())),'d':list(map(str,d.coeffs()))}for n,d in row]for row in co],'common_nine_kernel_denominator':list(map(str,K.coeffs())),'kernel_denominator_factors':[{'coefficients':list(map(str,f.coeffs())),'multiplicity':int(e)}for f,e in factors],'original12_scaled_full_kernel_images':list(map(str,images)),'native_denominator_union_radical':list(map(str,rad.coeffs())),'native_denominator_union_factors':[{'coefficients':list(map(str,f.coeffs())),'multiplicity':int(e)}for f,e in rad.factor()[1]],'scope':'Fresh6207/6208 originalsource+native3xALL1360polynomialidentities bindnecessities, freePw9 movedLEFT. Full9kernel hasunitblockK; validALLclosedκwithκ/nativeDs/Knonzero. No3constructionLassumption; thosemaydifferonτ2. Noentireτ2curveclassification/ASabsence. Furtherquotient/point/growthanalysispending.','seconds':time.monotonic()-st}
Path('work/6217_tau2_initial_nine_univariate_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k in ['status','kernel_denominator_factors','native_denominator_union_factors','seconds']},flush=True)
