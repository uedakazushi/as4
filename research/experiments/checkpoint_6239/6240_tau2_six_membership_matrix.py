from pathlib import Path
import json,struct,hashlib,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();s=json.load(open('work/6233_tau2_six_univariate_source.json'));fixed=json.load(open('work/6211_tau2_k2_small.json'))['iterations'][1];assert fixed['variables_before']==6
ctx=fmpq_mpoly_ctx.get(tuple('h'+str(i)for i in range(6))+('k',));H=ctx.gens()[:6];Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in s['original_all495_Pf8']];P=fmpq_mpoly(s['P'],ctx);source=[q*H[i]*H[j]for q in Q for i in range(6)for j in range(i,6)]+Phi;targets=[P*h for h in H];assert len(source)==810
def vec(p):
 d={}
 for ex,c in p.to_dict().items():
  assert sum(ex[:6])==4 and c.denominator==1 and int(ex[6])<256;row=sum(int(v)<<(4*j)for j,v in enumerate(ex[:6]));d.setdefault(row,{})[int(ex[6])]=int(c)
 return d
C=list(map(vec,source+targets));rows=sorted(set().union(*(set(c)for c in C)));ids=fixed['identities'][0]['actual_source_indices'];free=fixed['free_Pw_indices'];dep=fixed['dependent_Pw_indices'];chosen=ids+[810+j for j in free];assert len(ids)==119 and free==list(range(5))and dep==[5]and len(rows)==126
prime=1000000007
def ev(col,row):return sum(c*pow(2,e,prime)for e,c in col.get(row,{}).items())%prime
V=[[ev(C[j],r)for r in rows]for j in chosen];R,rank=nmod_mat(V,prime).rref();assert rank==124;mi=[next(j for j in range(len(rows))if R[i,j])for i in range(rank)];minor=[rows[i]for i in mi];keys=ids+[3000+j for j in free]+[3000+j for j in dep];out=Path('work/6240_tau2_six_membership_matrix.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,124,len(rows),len(dep)));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*len(minor),*minor))
 for j in chosen+[810+j for j in dep]:
  col=C[j];f.write(struct.pack('<I',len(col)))
  for row,dd in sorted(col.items()):
   ts=sorted(dd.items());f.write(struct.pack('<QI',row,len(ts)))
   for e,c in ts:
    ss=str(c).encode();f.write(struct.pack('<II',e,len(ss)));f.write(ss)
meta={'status':'UNIVARIATE_TAU2_SIX_SPACE_COMBINED_ORIGINAL_PLUS_FREE_PW_MATRIX_ONLY_NOT_NECESSITY_PROOF','coefficient_base':'QQ[k,k^-1],tau2, plusinitialD/K andexplicitcontentsunits','original_source_count':810,'selected_original_source_indices':ids,'free_Pw_indices':free,'dependent_Pw_indices':dep,'combined_basis_size':124,'all_rows':126,'minor_rows':minor,'source_keys':keys[:124],'target_keys':keys[124:],'selected_square_rank_at_k2':124,'binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'binary_bytes':out.stat().st_size,'max_k_source_degree':max(e for c in C for dd in c.values()for e in dd),'scope':'Fixedκ2finitebasis/minor selection only. 119actualpulledQ/Pfcolumns+5freePw, 1target. RequiresQQκproposalreconstructionandnativeALL126polynomialrowidentities, thenfreePwLEFT. Bindinitial9kernel andsourcecontentdomains, noautomaticclosedASclaim.','seconds':time.monotonic()-st}
Path('work/6240_tau2_six_membership_matrix.json').write_text(json.dumps(meta,indent=2)+'\n');print({k:v for k,v in meta.items()if not isinstance(v,list)},flush=True)
