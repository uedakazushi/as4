from pathlib import Path
import json,time,struct,hashlib
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
start=time.monotonic();s=json.load(open('work/6164_k2plus1_gaussian_source.json'));ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('i',));Z=ctx.gens()[:12];Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in s['original_all495_Pf8']];P=fmpq_mpoly(s['P'],ctx);source=[q*Z[i]*Z[j]for q in Q for i in range(12)for j in range(i,12)]+Phi;targets=[P*z for z in Z]
def vec(p):
 d={}
 for ex,c in p.to_dict().items():
  assert sum(ex[:12])==4 and int(ex[12])in[0,1]and c.denominator==1;row=sum(int(e)<<(4*j)for j,e in enumerate(ex[:12]));d.setdefault(row,[0,0])[int(ex[12])]+=int(c)
 return d
C=list(map(vec,source+targets));rows=sorted(set().union(*(set(c)for c in C)));prime=1000000009;root=int(S.sqrt_mod(prime-1,prime));V=[[(c.get(r,[0,0])[0]+root*c.get(r,[0,0])[1])%prime for r in rows]for c in C];order=sorted(range(1665),key=lambda j:(len(C[j]),sum(abs(x).bit_length()for v in C[j].values()for x in v),j));R,rank=nmod_mat([[V[j][i]for j in order+list(range(1665,1677))]for i in range(len(rows))],prime).rref();pivot=[next(j for j in range(1677)if R[i,j])for i in range(rank)];ids=[order[j]for j in pivot if j<1665];free=[j-1665 for j in pivot if j>=1665];rhs=[j for j in range(12)if j not in free];chosen=ids+[1665+j for j in free]
RR,rr=nmod_mat([V[j]for j in chosen],prime).rref();assert rr==rank;mi=[next(j for j in range(len(rows))if RR[i,j])for i in range(rank)];minor=[rows[i]for i in mi]
conjugate=nmod_mat([[(C[j].get(rows[i],[0,0])[0]-root*C[j].get(rows[i],[0,0])[1])%prime for i in mi]for j in chosen],prime).rank();assert conjugate==rank,'NEED_COMMON_BASIS_AT_CONJUGATE_EMBEDDING'
keys=ids+[3000+j for j in free]+[3000+j for j in rhs];out=Path('work/6165_gaussian_combined_matrix.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,rank,len(rows),len(rhs)));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*rank,*minor))
 for j in chosen+[1665+j for j in rhs]:
  col=C[j];f.write(struct.pack('<I',len(col)))
  for r,ab in sorted(col.items()):
   nz=[(e,c)for e,c in enumerate(ab)if c];f.write(struct.pack('<QI',r,len(nz)))
   for e,c in nz:
    ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
report={'status':'FINITE_PRIME_GAUSSIAN_CONSTANT_COMBINED_SOURCE_AND_FREE_PW_SELECTOR_ONLY','coefficient_field':'QQ(i), i²=-1; binaryk exponent0/1 encodesi, not a free parameter','prime':prime,'root_i':root,'source_rank':len(ids),'combined_rank':rank,'all_rows':len(rows),'free_Pw_indices':free,'dependent_Pw_indices':rhs,'original_source_indices':ids,'source_keys':keys[:rank],'target_keys':keys[rank:],'minor_rows':minor,'same_selected_minor_rank_at_both_embeddings':conjugate,'binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'binary_bytes':out.stat().st_size,'scope':'FreePw columns NOTassumedvanishing; needGaussianQQfield reconstructionandnativeALLrowreal/imag integeridentitiesmodi²+1, thenmovefreePwleft. Ordinaryunivariateintegeridentitybackend isNOTappropriate forcomplexcoefficientproducts.','seconds':time.monotonic()-start}
Path('work/6165_gaussian_combined_matrix.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k not in ['source_keys','target_keys','minor_rows','original_source_indices']},flush=True)
