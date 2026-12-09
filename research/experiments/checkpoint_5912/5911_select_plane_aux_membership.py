from pathlib import Path
import json,itertools,struct,time,math
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();d=json.load(open('work/5910_simple_plane_in_global_and_six.json'));cx=fmpq_mpoly_ctx.get(('S','F','W','k','tau'));S,F,W,k,tau=cx.gens();Q=[fmpq_mpoly(p,cx)for p in d['plane_Q15']];Phi=[fmpq_mpoly(p,cx)for p in d['plane_Phi33']];P=fmpq_mpoly(d['plane_P'],cx);aux=[fmpq_mpoly(p,cx)for p in d['auxiliary_conics']];cubs=[S**i*F**j*W**(3-i-j)for i in range(4)for j in range(4-i)];sources=[q*c for q in Q for c in cubs]+[p*v for p in Phi for v in[S,F,W]];targets=[P*q for q in aux];vectors=[];degrees=[];sizes=[];scalings=[];allrows=set();prime=1009;at=(8,9)
for p in sources+targets:
 ds=1
 for c in p.to_dict().values():
  import math
  ds=math.lcm(ds,int(c.denominator))
 scalings.append(ds);p*=ds;v={};degree=0
 for ex,c in p.to_dict().items():row=sum(int(e)<<(4*j)for j,e in enumerate(ex[:3]));ee=int(ex[3])|(int(ex[4])<<8);v.setdefault(row,{})[ee]=int(c);allrows.add(row);degree=max(degree,int(ex[3]+ex[4]))
 vectors.append(v);degrees.append(degree);sizes.append(len(p))
rows=sorted(allrows);assert len(rows)==21
mv=[[sum(c*pow(at[0],e&255,prime)*pow(at[1],(e>>8)&255,prime)for e,c in v.get(row,{}).items())%prime for row in rows]for v in vectors];ns=len(sources);order=sorted(range(ns),key=lambda j:(degrees[j],sizes[j],len(vectors[j]),j));R,rank=nmod_mat([[mv[j][r]for j in order]for r in range(21)],prime).rref();assert rank==17;columns=[order[next(j for j in range(ns)if R[i,j])]for i in range(17)];AR,rr=nmod_mat([mv[j]for j in columns],prime).rref();assert rr==17;minor=[rows[next(j for j in range(21)if AR[i,j])]for i in range(17)];chosen=columns+[ns,ns+1];out=Path('work/5911_plane_aux17_matrix.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,17,21,2));f.write(struct.pack('<'+'I'*19,*(j if j<ns else 2000+j-ns for j in chosen)));f.write(struct.pack('<'+'Q'*17,*minor))
 for j in chosen:
  v=vectors[j];f.write(struct.pack('<I',len(v)))
  for row,dd in sorted(v.items()):
   f.write(struct.pack('<QI',row,len(dd)))
   for e,c in sorted(dd.items()):b=str(c).encode();f.write(struct.pack('<II',e,len(b)));f.write(b)
meta={'status':'PLANE_AUX_17_SOURCE_PROPOSAL_NOT_GENERIC_MEMBERSHIP','constant_column_scalings':scalings,'source_count':ns,'selected_sources':columns,'row_minor':minor,'all_rows':21,'targets':2,'bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/5911_plane_aux17_matrix.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta,flush=True)
