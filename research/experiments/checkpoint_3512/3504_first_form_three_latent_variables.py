from pathlib import Path
import json,gzip,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3503_six_variable_model.json.gz').read_bytes()));old=fmpq_mpoly_ctx.get(tuple(D['variables']+['x','y','t']),ordering='lex');ctx=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');h,v4,v5,x,y,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);equations=[fmpq_mpoly(q,old)for q in D['quadrics']];byorigin={r['original_quad_index']:i for i,r in enumerate(D['origins'])};elim=[equations[byorigin[j]]for j in [161,74,41]];unknown_indices=[3,4,5];coeff=[];rhs=[]
def translate(m):return(m[0],m[1],m[2],m[6],m[7],m[8])
for q in elim:
 cc=[{}for _ in range(3)];rr={}
 for m,c in q.to_dict().items():
  powers=[m[j]for j in unknown_indices];assert sum(powers)<=1
  if any(powers):cc[powers.index(1)][translate(m)]=c
  else:rr[translate(m)]=c
 coeff.append([ctx.from_dict(r)for r in cc]);rhs.append(-ctx.from_dict(rr))
def det3(M):return M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0])
den=det3(coeff);nums=[]
for col in range(3):nums.append(det3([[rhs[i]if j==col else coeff[i][j]for j in range(3)]for i in range(3)]))
assert all(sum((coeff[i][j]*nums[j]for j in range(3)),zero)==rhs[i]*den for i in range(3));print('LATENT_CRAMER_PASS','den',den,'numterms',list(map(len,nums)),time.monotonic()-st,flush=True)
# Divide only factors of the known denominator, whose seed values are units.
known=den;out=[];orig=[];seen=set()
for i,q in enumerate(equations):
 groups={}
 for m,c in q.to_dict().items():groups.setdefault(tuple(m[j]for j in unknown_indices),{})[translate(m)]=c
 qq=zero
 for powers,co in groups.items():
  term=ctx.from_dict(co)*den**(2-sum(powers))
  for j,e in enumerate(powers):
   if e:term*=nums[j]**e
  qq+=term
 if not qq:continue
 while True:
  g=qq.gcd(known)
  if g.total_degree()==0:break
  qq=qq//g
 qq/=qq.leading_coefficient();key=str(qq)
 if key not in seen:seen.add(key);out.append(qq);orig.append(i)
 if i%30==0:print('LATENT_REDUCTION',i+1,'unique',len(out),'maxterms',max(map(len,out)),time.monotonic()-st,flush=True)
report={'status':'THREE_LATENT_VARIABLES_CANDIDATE_NOT_GENERIC_PF_PROOF','variables':['hh','v4','v5'],'six_variable_denominator':str(den),'six_variable_numerators':list(map(str,nums)),'eliminated_variables':['uu','v7','v9'],'linear_elimination_source_indices':[161,74,41],'equations':list(map(str,out)),'origins_in_six_variable_model':orig,'seconds':time.monotonic()-st};Path('work/3504_three_latent_model.json.gz').write_bytes(gzip.compress(json.dumps(report).encode()));print('LATENT_REDUCTION_DONE',len(out),'minterms',sorted(map(len,out))[:15],time.monotonic()-st,flush=True)
for i in sorted(range(len(out)),key=lambda j:len(out[j]))[:5]:print('LATENT_SMALL',i,'terms',len(out[i]),out[i]if len(out[i])<40 else str(out[i])[:100],flush=True)
for char in ['0','1009']:
 lines=['ring r=('+char+',x,y,t),(hh,v4,v5),dp;','option(redSB);','ideal I='+','.join(map(str,out))+';','int t0=timer;','ideal G=std(I);','print("LATENT_GB_SIZE="+string(size(G)));','print("LATENT_GB_VDIM="+string(vdim(G)));','print("LATENT_GB_TIME="+string(timer-t0));','write("work/3504_GB_'+char+'.txt",G);','print("LATENT_GB_COMPLETE");','quit;'];Path('work/3504_three_latent_'+char+'.sing').write_text('\n'.join(lines)+'\n')
