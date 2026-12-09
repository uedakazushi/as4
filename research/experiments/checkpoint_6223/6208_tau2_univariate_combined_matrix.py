from pathlib import Path
import json,struct,time,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();s=json.load(open('work/6207_tau2_univariate_source.json'));fixed=json.load(open('work/6183_k2_tau2_matrix.json'));ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k',));Z=ctx.gens()[:12];Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in s['original_all495_Pf8']];P=fmpq_mpoly(s['P'],ctx);source=[q*Z[i]*Z[j]for q in Q for i in range(12)for j in range(i,12)]+Phi;targets=[P*z for z in Z]
def vec(p):
 d={}
 for ex,c in p.to_dict().items():
  assert sum(ex[:12])==4 and c.denominator==1 and int(ex[12])<256;row=sum(int(v)<<(4*j)for j,v in enumerate(ex[:12]));d.setdefault(row,{})[int(ex[12])]=int(c)
 return d
C=list(map(vec,source+targets));rows=sorted(set().union(*(set(c)for c in C)));ids=fixed['original_source_indices'];free=fixed['free_Pw_indices'];dep=fixed['dependent_Pw_indices'];chosen=ids+[1665+j for j in free];n=len(chosen);minor=fixed['minor_rows'];assert len(minor)==n and n==1135 and len(rows)==1360
prime=1000000007
def ev(col,r):return sum(c*pow(2,e,prime)for e,c in col.get(r,{}).items())%prime
rank=nmod_mat([[ev(C[j],r)for j in chosen]for r in minor],prime).rank();assert rank==n
keys=ids+[3000+j for j in free]+[3000+j for j in dep];out=Path('work/6208_tau2_univariate_matrix.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,n,len(rows),len(dep)));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*n,*minor))
 for j in chosen+[1665+j for j in dep]:
  col=C[j];f.write(struct.pack('<I',len(col)))
  for r,dd in sorted(col.items()):
   ts=[(e,c)for e,c in sorted(dd.items())if c];f.write(struct.pack('<QI',r,len(ts)))
   for e,c in ts:
    v=str(c).encode();f.write(struct.pack('<II',e,len(v)));f.write(v)
outmeta={'status':'TAU2_UNIVARIATE_ORIGINAL_PLUS_FREE_PW_MATRIX_ONLY_NOT_MEMBERSHIP','tau':'2','selected_original_source_indices':ids,'free_Pw_indices':free,'dependent_Pw_indices':dep,'combined_basis_size':n,'all_rows':len(rows),'minor_rows':minor,'source_keys':keys[:n],'target_keys':keys[n:],'same_minor_rank_at_k2':rank,'binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'binary_bytes':out.stat().st_size,'max_k_source_degree':max(e for c in C for dd in c.values()for e in dd),'seconds':time.monotonic()-st}
Path('work/6208_tau2_univariate_matrix.json').write_text(json.dumps(outmeta,indent=2)+'\n');print({k:v for k,v in outmeta.items()if not isinstance(v,list)},flush=True)
