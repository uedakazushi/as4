from pathlib import Path
import json,gzip,time,math
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
st=time.monotonic();p=576460752303424801;q=576460752303425221;mod=p*q;iv=pow(p,-1,q);bound=math.isqrt(mod//2)
def recon(c):
 r0,r1=mod,c;t0,t1=0,1
 while r1>bound:k=r0//r1;r0,r1=r1,r0-k*r1;t0,t1=t1,t0-k*t1
 if t1<0:r1,t1=-r1,-t1
 assert t1 and abs(t1)<=bound and math.gcd(r1,t1)==1
 return fmpq(r1,t1)
A=json.loads(gzip.decompress(Path('work/3493_global_low_linear_'+str(p)+'_d4.json.gz').read_bytes()));B=json.loads(gzip.decompress(Path('work/3493_global_low_linear_'+str(q)+'_d4.json.gz').read_bytes()));assert A['nullity']==B['nullity']==14;R=[[recon(a+p*((b-a)*iv%q))for a,b in zip(ar,br)]for ar,br in zip(A['rref_rows'],B['rref_rows'])];ctx=fmpq_mpoly_ctx.get(('z','x','y','t'),ordering='lex');z,x,y,t=ctx.gens();zero=ctx.constant(0);pm=[x**a*y**b*t**c for a,b,c in A['parameter_monomials']];L=[[sum((row[j*len(pm)+k]*pm[k]for k in range(len(pm))),zero)for j in range(12)]for row in R]
D=json.loads(gzip.decompress(Path('work/3480_global_QQ_candidate_model.json.gz').read_bytes()));G=[ctx.from_dict({(k,a,b,c):fmpq(v)for k,row in enumerate(rows)for a,b,c,v in row})for rows in D['trace_coefficients']]
for i,row in enumerate(L):
 assert not sum((a*b for a,b in zip(row,G)),zero);print('PASS_EXACT_QQ_TRACE_LINEAR_RELATION',i+1,time.monotonic()-st,flush=True)
D={'status':'PASS_THREE_QQ_POLYNOMIAL_LINEAR_RELATIONS_OF_CANDIDATE_TRACE_NOT_PF_PROOF','rows':[[str(c)for c in row]for row in L],'seconds':time.monotonic()-st};Path('work/3497_exact_QQ_linear_relations_d4.json').write_text(json.dumps(D,indent=2)+'\n')

base=fmpq_mat([[c.to_dict().get((0,0,0,0),0)for c in row]for row in L]);RR,rank=base.transpose().rref();piv=[];j=0
for i in range(rank):
 while not RR[i,j]:j+=1
 piv.append(j);j+=1
print('EXACT_LINEAR_BASE_RANK',rank,'selected_rows',piv,flush=True)
Path('work/3497_selected_QQ_linear_relations.json').write_text(json.dumps({'base_rank':rank,'selected_rows':piv,'rows':[[str(c)for c in L[i]]for i in piv]},indent=2)+'\n')
