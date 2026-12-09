from pathlib import Path
import json,struct,hashlib,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();s=json.load(open('work/6218_tau2_nine_univariate_source.json'));fixed=json.load(open('work/6211_tau2_k2_small.json'))['iterations'][0];assert fixed['variables_before']==9
ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(9))+('k',));H=ctx.gens()[:9];Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in s['original_all495_Pf8']];P=fmpq_mpoly(s['P'],ctx);source=[q*H[i]*H[j]for q in Q for i in range(9)for j in range(i,9)]+Phi;targets=[P*h for h in H];assert len(source)==1170
def vec(p):
 d={}
 for ex,c in p.to_dict().items():
  assert sum(ex[:9])==4 and c.denominator==1 and int(ex[9])<256;row=sum(int(v)<<(4*j)for j,v in enumerate(ex[:9]));d.setdefault(row,{})[int(ex[9])]=int(c)
 return d
C=list(map(vec,source+targets));rows=sorted(set().union(*(set(c)for c in C)));ids=fixed['identities'][0]['actual_source_indices'];free=fixed['free_Pw_indices'];dep=fixed['dependent_Pw_indices'];chosen=ids+[1170+j for j in free];assert len(ids)==468 and free==list(range(6))and dep==[6,7,8]and len(rows)==495
prime=1000000007
def ev(col,row):return sum(c*pow(2,e,prime)for e,c in col.get(row,{}).items())%prime
V=[[ev(C[j],r)for r in rows]for j in chosen];R,rank=nmod_mat(V,prime).rref();assert rank==474;mi=[next(j for j in range(len(rows))if R[i,j])for i in range(rank)];minor=[rows[i]for i in mi];keys=ids+[3000+j for j in free]+[3000+j for j in dep];out=Path('work/6230_tau2_nine_membership_matrix.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,474,len(rows),len(dep)));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*len(minor),*minor))
 for j in chosen+[1170+j for j in dep]:
  col=C[j];f.write(struct.pack('<I',len(col)))
  for row,dd in sorted(col.items()):
   ts=sorted(dd.items());f.write(struct.pack('<QI',row,len(ts)))
   for e,c in ts:
    ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
meta={'status':'UNIVARIATE_TAU2_NINE_SPACE_COMBINED_ORIGINAL_PLUS_FREE_PW_MATRIX_ONLY_NOT_NECESSITY_PROOF','coefficient_base':'QQ[k,k^-1],tau2, plusinitialD/K andexplicitcontentsunits','original_source_count':1170,'selected_original_source_indices':ids,'free_Pw_indices':free,'dependent_Pw_indices':dep,'combined_basis_size':474,'all_rows':495,'minor_rows':minor,'source_keys':keys[:474],'target_keys':keys[474:],'selected_square_rank_at_k2':474,'binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'binary_bytes':out.stat().st_size,'max_k_source_degree':max(e for c in C for dd in c.values()for e in dd),'scope':'Fixedκ2finitebasis/minor selection only. 468actualpulledQ/Pfcolumns+6freePw, 3targets. RequiresQQκproposalreconstructionandnativeALL495polynomialrowidentities, thenfreePwLEFT. Bindinitial9kernel andsourcecontentdomains, noautomaticclosedASclaim.','seconds':time.monotonic()-st}
Path('work/6230_tau2_nine_membership_matrix.json').write_text(json.dumps(meta,indent=2)+'\n');print({k:v for k,v in meta.items()if not isinstance(v,list)},flush=True)
