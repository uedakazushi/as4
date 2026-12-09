from pathlib import Path
import json,gzip,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();s=json.load(open('work/6164_k2plus1_gaussian_source.json'));meta=json.load(open('work/6165_gaussian_combined_matrix.json'));pos='work/6169_gaussian_integer_positive';report=json.load(open(pos+'.json'));assert report['status']=='PASS_EXACT_GAUSSIAN_INTEGER_ALL_SOURCE_ROWS'
free=meta['free_Pw_indices'];dep=meta['dependent_Pw_indices'];n=meta['combined_rank'];assert report['source_functions_per_target']==n and report['targets']==len(dep)and report['all_rows_checked']==1360
old=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('i',));ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(len(free)))+('i',));H=ctx.gens()[:-1];ii=ctx.gens()[-1];images=[None]*12;lines=[]
def reduce(p):
 d={}
 for ex,c in p.to_dict().items():
  key=tuple(map(int,ex[:-1]))+(int(ex[-1])%2,);d[key]=d.get(key,fmpq(0))+c*(-1)**(int(ex[-1])//2%2)
 return p.context().from_dict(d)
for i,j in enumerate(free):images[j]=H[i]
for a,j in enumerate(dep):
 o=json.load(gzip.open(pos+'.target'+str(a)+'.literal.json.gz','rt'));assert o['target_key']==3000+j;D=fmpq(o['common_denominator']);N=o['cleared_gaussian_source_numerators'];assert D>0 and len(N)==n
 co=[(fmpq(ab[0])/D,fmpq(ab[1])/D)for ab in N[-len(free):]]
 images[j]=sum(((re+im*ii)*h for (re,im),h in zip(co,H)),ctx.constant(0))
 line=old.gen(j)-sum(((re+im*old.gens()[-1])*old.gen(h)for (re,im),h in zip(co,free)),old.constant(0));lines.append(str(line))
for line in lines:assert not reduce(fmpq_mpoly(line,old).compose(*images,ii))
contents=[]
def restrict(text):
 p=reduce(fmpq_mpoly(text,old).compose(*images,ii))
 if not p:contents.append({'zero':True});return p
 clear=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=clear;g=math.gcd(*(abs(int(c))for c in p.to_dict().values()));contents.append({'cleared_denominator':str(clear),'integer_content':str(g)});return p/g
Q=[restrict(t)for t in s['quadrics']];Phi=[restrict(t)for t in s['original_all495_Pf8']];P=restrict(s['P']);assert P
out={'status':'PASS_ORIGINAL_GAUSSIAN_FIVE_LINEAR_NECESSITIES_ALL1360_ROWS_AND_FULL_SEVEN_KERNEL','coefficient_field':'QQ(i),i²=-1,k=i,tau2; both embeddings','free_original_coordinate_indices':free,'dependent_original_coordinate_indices':dep,'original12_kernel_images':list(map(str,images)),'necessary_linear_forms':lines,'quadrics':list(map(str,Q)),'original_all495_Pf8':list(map(str,Phi)),'P':str(P),'removed_only_nonzero_QQ_constants':contents,'scope':'CombinedfreePw movedLEFT beforeusingPunit; fullkernel via unitdependentI5 block. Positiveallrows sourcebinding from6164/6165; actualnegative6171. Candidateclassification/ASpending.','seconds':time.monotonic()-st}
Path('work/6172_gaussian_seven_model.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'Qterms',list(map(len,Q)),'Pfmax',max(map(len,Phi)),'Pterms',len(P),'seconds',out['seconds'],flush=True)
