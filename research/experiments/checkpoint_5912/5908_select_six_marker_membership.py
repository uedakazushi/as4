from pathlib import Path
import json,struct,itertools,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5906_conditional_six_free_model.json'));lm=json.load(open('work/5907_six_free_marker_tests.json'));cx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));V=cx.gens()[:6];Q=[fmpq_mpoly(p,cx)for p in d['quadrics']];Phi=[fmpq_mpoly(p,cx)for p in d['Phi33']];P=fmpq_mpoly(d['P'],cx);lines=[fmpq_mpoly(p,cx)for p in lm['marker_linears']];sources=[q*V[i]*V[j]for q in Q for i in range(6)for j in range(i,6)]+Phi;targets=[P*p for p in lines];allpolys=sources+targets;vectors=[];modvec=[];degrees=[];sizes=[];allrows=set();prime=1009;at=(8,9)
for p in allpolys:
 v={};deg=0
 for ex,c in p.to_dict().items():
  assert c.denominator==1;row=sum(int(a)<<(4*j)for j,a in enumerate(ex[:6]));ee=int(ex[6])|(int(ex[7])<<8);v.setdefault(row,{})[ee]=int(c);deg=max(deg,int(ex[6]+ex[7]));allrows.add(row)
 vectors.append(v);degrees.append(deg);sizes.append(len(p))
rows=sorted(allrows);assert len(rows)==126
for v in vectors:modvec.append([sum(c*pow(at[0],e&255,prime)*pow(at[1],(e>>8)&255,prime)for e,c in v.get(row,{}).items())%prime for row in rows])
order=sorted(range(348),key=lambda j:(degrees[j],sizes[j],len(vectors[j]),j));R,rank=nmod_mat([[modvec[j][r]for j in order]for r in range(126)],prime).rref();assert rank==114;cols=[order[next(j for j in range(348)if R[i,j])]for i in range(rank)];AR,rr=nmod_mat([modvec[j]for j in cols],prime).rref();assert rr==114;minor=[rows[next(j for j in range(126)if AR[i,j])]for i in range(rr)];chosen=cols+[348,349,350];path=Path('work/5908_six_marker114_matrix.bin')
with path.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,114,126,3));f.write(struct.pack('<'+'I'*117,*(j if j<348 else 2000+j-348 for j in chosen)));f.write(struct.pack('<'+'Q'*114,*minor))
 for j in chosen:
  v=vectors[j];f.write(struct.pack('<I',len(v)))
  for row,dd in sorted(v.items()):
   f.write(struct.pack('<QI',row,len(dd)))
   for ex,c in sorted(dd.items()):cs=str(c).encode();f.write(struct.pack('<II',ex,len(cs)));f.write(cs)
meta={'status':'GF_SELECTED_SIX_VARIABLE_MARKER_P_LINEAR_MEMBERSHIP_MATRIX_NOT_GENERIC_PROOF','selected_source_columns':cols,'minor_rows':minor,'all_rows':126,'source_count':114,'target_count':3,'source_shape':[126,348],'bytes':path.stat().st_size,'seconds':time.monotonic()-st};Path('work/5908_six_marker114_matrix.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta,flush=True)
