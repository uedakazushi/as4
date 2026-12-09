from pathlib import Path
import json,gzip,time,sys,functools,resource
from flint import fmpq,nmod_mpoly,nmod_mpoly_ctx
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();prime=1000000007;ctx=nmod_mpoly_ctx.get(('z','x','y','t'),prime,ordering='lex');z,x,y,t=ctx.gens();zero=ctx.constant(0)
def say(*v):print(*v,'sec',round(time.monotonic()-st,2),'RSSMiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024,flush=True)
D=json.loads(gzip.decompress(Path('work/3480_global_QQ_candidate_model.json.gz').read_bytes()))
def modq(v):
 q=fmpq(v);return int(q.numerator)*pow(int(q.denominator),-1,prime)%prime
def poly(rows):return ctx.from_dict({(k,a,b,c):modq(v)for k,row in enumerate(rows)for a,b,c,v in row})
F=poly(D['charpoly_coefficients']);G=[poly(row)for row in D['trace_coefficients']];Fp=F.derivative('z');assert G[11]==Fp;assert G[10]==z*Fp-12*F
say('TRACE_PRIMITIVE_IDENTITIES_PASS','Fterms',len(F),'Gterms',[len(g)for g in G])
K=json.loads(gzip.decompress(Path('work/3474_first_form_global_canonical_kernel.json.gz').read_bytes()));N=[[nmod_mpoly(c,ctx)for c in row]for row in K['kernel_numerator']]
C=[[zero for j in range(12)]for i in range(12)]
for row,(i,j)in enumerate(PAIRS):
 C[i][j]=sum((N[row][k]*G[k]for k in range(12)),zero);C[j][i]=-C[i][j]
say('C_BUILT','terms',[len(C[i][j])for i,j in PAIRS])
@functools.cache
def pf(ids):
 if not ids:return ctx.constant(1)
 if len(ids)==2:return C[ids[0]][ids[1]]
 a=ids[0];out=zero
 for j in range(1,len(ids)):
  tail=pf(ids[1:j]+ids[j+1:]);out=out+((-1)**(j+1))*C[a][ids[j]]*tail
  if len(ids)==8:say('PF8_PART',j,'terms',len(out))
 if len(ids)>=6:say('PF_DONE',ids,'terms',len(out))
 return out
ids=tuple(map(int,sys.argv[1].split(',')))if len(sys.argv)>1 else tuple(range(8))
P=pf(ids);say('PF_DIV_BEGIN','terms',len(P));Q,R=divmod(P,F);say('PF_DIV_RESULT','Qterms',len(Q),'Rterms',len(R));assert not R
Path('work/3487_Pf_'+''.join(map(str,ids))+'_report.json').write_text(json.dumps({'status':'PASS_ONE_ORIGINAL_QQ_PFAFFIAN_DIVISIBILITY_ONLY','ids':ids,'quotient_terms':len(Q),'remainder_terms':len(R),'seconds':time.monotonic()-st})+'\n')
