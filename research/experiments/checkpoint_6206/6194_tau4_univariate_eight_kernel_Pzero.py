from pathlib import Path
import json,gzip,time,math,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq,fmpq_poly
st=time.monotonic();source=json.load(open('work/6189_tau4_univariate_source.json'));meta=json.load(open(sys.argv[1]if len(sys.argv)>1 else'work/6190_tau4_univariate_matrix.json'));pos=sys.argv[2]if len(sys.argv)>2 else'work/6191_tau4_univariate_integer_positive';prefix=sys.argv[3]if len(sys.argv)>3 else'work/6194_tau4_univariate_empty_chart';report=json.load(open(pos+'.json'));assert report['status']=='PASS_EXACT_ZZ_CLEARED_GLOBAL_ALL_RESIDUAL_ROWS'
free=meta['free_Pw_indices'];dep=meta['dependent_Pw_indices'];n=meta['combined_basis_size'];assert (n,report['source_functions_per_target'],report['targets'],report['all_rows_checked'])==(1082,1082,8,1360)
pc=fmpq_mpoly_ctx.get(('k','tau','unused'));old=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k',));new=fmpq_mpoly_ctx.get(('h0','h1','h2','h3','k'));H=new.gens()[:4];k=new.gens()[-1]
def parse(text):
 p=fmpq_mpoly(text,pc);assert all(ex[1:]==(0,0)for ex in p.monoms());dd={int(ex[0]):c for ex,c in p.to_dict().items()};return fmpq_poly([dd.get(i,0)for i in range(max(dd,default=-1)+1)])
def encode(p):return list(map(str,p.coeffs()))
def embed(p):return new.from_dict({(0,0,0,0,j):c for j,c in enumerate(p.coeffs())if c})
Ds=[];co=[];necessary=[]
for a,j in enumerate(dep):
 o=json.load(gzip.open(pos+'.target'+str(a)+'.literal.json.gz','rt'));assert o['target_key']==3000+j;D=parse(o['common_denominator']);assert D;N=o['cleared_residual_source_numerators'];assert len(N)==n;Ds.append(D);row=[]
 for t in N[-4:]:
  p=parse(t);g=p.gcd(D);num=p//g;den=D//g;lead=den.leading_coefficient();num/=lead;den/=lead;row.append((num,den))
 co.append(row);necessary.append({'dependent_coordinate':j,'coefficient_rational_functions':[{'n':encode(p),'d':encode(q)}for p,q in row]})
K=fmpq_poly([1])
for row in co:
 for p,d in row:K=K//K.gcd(d)*d
images=[None]*12
for a,j in enumerate(free):images[j]=embed(K)*H[a]
for a,j in enumerate(dep):images[j]=sum((embed(p*(K//d))*H[b]for b,(p,d)in enumerate(co[a])),new.constant(0))
for a,j in enumerate(dep):
 row=embed(K)*images[j]-sum((embed(p*(K//d))*images[fr]for fr,(p,d)in zip(free,co[a])),new.constant(0));assert not row
P=fmpq_mpoly(source['P'],old);pulled=P.compose(*images,k);assert not pulled,'P_NOT_IDENTICALLY_ZERO_ON_EXACT_KERNEL'
def factors(p):
 unit,fs=p.factor();return [{'coefficients':encode(f),'degree':f.degree(),'multiplicity':int(e)}for f,e in fs]
union=fmpq_poly([1])
for D in Ds+[K]:union=union//union.gcd(D)*D
unit,fs=union.factor();rad=union//union.gcd(union.derivative());rad/=rad.leading_coefficient();rebuild=fmpq_poly([unit])
for f,e in fs:rebuild*=f**int(e)
assert rebuild==union
out={'status':'PASS_UNIVARIATE_TAU4_EIGHT_NATIVE_ALL1360_LINEAR_NECESSITIES_FORCE_P_ZERO_ON_EXPLICIT_CLOSED_OPEN_BASE','coefficient_base':'QQ[k,k^-1],tau4','free_original_coordinate_indices':free,'dependent_original_coordinate_indices':dep,'all_eight_integer_denominators':[encode(D)for D in Ds],'all_eight_integer_denominator_factors':[factors(D)for D in Ds],'necessary_linear_coefficients':necessary,'common_four_kernel_denominator':encode(K),'common_four_kernel_denominator_factors':factors(K),'scaled_full_four_kernel_images':list(map(str,images)),'original_P_pullback_identically_zero':True,'excluded_denominator_radical':encode(rad),'excluded_denominator_radical_factors':factors(rad),'scope':'EMPTY specifiedoriginalPunitrank6chart onALLclosedk withkandALLnativeDandkernelKnonzero; notjustgeneric. Rank4kernelwithunitfreeblockK; nootherparametercontentremoved. AtrootsofD/Kneednewframesorindividualproof. Othercharts/fullAS4stillopen.','seconds':time.monotonic()-st}
Path(prefix+'.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items()if k not in ['scaled_full_four_kernel_images','necessary_linear_coefficients','all_eight_integer_denominators','all_eight_integer_denominator_factors']},flush=True)
