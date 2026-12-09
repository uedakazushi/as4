from pathlib import Path
import struct,json,time,math
from flint import nmod_mat,fmpq_mat
st=time.monotonic();data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=0

def ui():
 global pos
 v=struct.unpack_from('<I',data,pos)[0];pos+=4;return v

def uq():
 global pos
 v=struct.unpack_from('<Q',data,pos)[0];pos+=8;return v
assert ui()==0x4153344B;ui();ns,nt=ui(),ui();assert(ns,nt)==(708,9);cols=[];allrows=set();prime=1009;ev=[];evQQ=[]
for j in range(ns+nt):
 ui();col={};mod={};qq={}
 for h in range(ui()):
  row=uq();dd={}
  for i in range(ui()):
   ex=ui();length=ui();co=int(data[pos:pos+length]);pos+=length;dd[ex]=co
  col[row]=dd;value=sum(c*8**(e&255)*9**((e>>8)&255)for e,c in dd.items());mod[row]=value%prime;qq[row]=value;allrows.add(row)
 cols.append(col);ev.append(mod);evQQ.append(qq)
assert pos==len(data);rows=sorted(allrows);assert len(rows)==495;ids=json.load(open('work/5896_conditional472_matrix.json'))['source_indices'];assert len(ids)==466;R,rank=nmod_mat([[ev[j].get(r,0)for r in rows]for j in ids],prime).rref();assert rank==466;pivotidx=[next(i for i in range(495)if R[j,i])for j in range(rank)];freeidx=[i for i in range(495)if i not in pivotidx];piv=[rows[i]for i in pivotidx];free=[rows[i]for i in freeidx];assert len(free)==29
matrix=nmod_mat([[ev[j].get(r,0)for r in piv]for j in ids],prime);rhs=nmod_mat([[ev[j].get(r,0)for r in free]for j in ids],prime);W=matrix.solve(rhs);subset=[]
for q in[0,7,14,21,28]:
 nonzero=[j for j in range(466)if W[j,q]]
 for at in[0,233,465]:
  j=min(nonzero,key=lambda j:abs(j-at));index=466*q+j
  if index not in subset:subset.append(index)
Path('work/5993_left_kernel_pilot_indices.txt').write_text('\n'.join(map(str,subset))+'\n');out=Path('work/5993_canonical_left_kernel466_29_matrix.bin');terms=0
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,466,466,29));keys=list(range(466))+[2000+j for j in range(29)];f.write(struct.pack('<'+'I'*495,*keys));f.write(struct.pack('<'+'Q'*466,*range(466)))
 for r in piv+free:
  entries={i:cols[j][r]for i,j in enumerate(ids)if r in cols[j]};f.write(struct.pack('<I',len(entries)))
  for i,dd in sorted(entries.items()):
   f.write(struct.pack('<QI',i,len(dd)))
   for e,c in sorted(dd.items()):bs=str(c).encode();f.write(struct.pack('<II',e,len(bs)));f.write(bs);terms+=1
# A rational snapshot validates the transposition and all original sources.
gcds=[math.gcd(*evQQ[j].values())for j in ids];A=fmpq_mat([[evQQ[j].get(r,0)//g for r in piv]for j,g in zip(ids,gcds)]);B=fmpq_mat([[evQQ[j].get(r,0)//g for r in free]for j,g in zip(ids,gcds)]);WW=A.solve(B);AA=fmpq_mat([[evQQ[j].get(r,0)for r in piv]for j in range(708)]);BB=fmpq_mat([[evQQ[j].get(r,0)for r in free]for j in range(708)]);assert AA*WW==BB
report={'status':'CANONICAL_LEFT_KERNEL_TRANSPOSE_INPUT_AND_ALL708_QQ_POINT_SNAPSHOT_PASS_NOT_GENERIC_PROOF','source_basis_indices':ids,'pivot_monomial_indices':pivotidx,'free_monomial_indices':freeidx,'pivot_monomial_keys':piv,'free_monomial_keys':free,'left_kernel_rank':29,'source_rank_positive_point':466,'parameter_point':[8,9],'QQ_snapshot_all708_sources_checked':True,'input_bytes':out.stat().st_size,'integer_parameter_terms':terms,'pilot_indices':subset,'proof_strategy':'Reconstruct W_qj with Lq=e_freeq-sum W_qj e_pivotj. Verify ALL708 original source columns and PA0 are annihilated overQQ(k,tau). Independent normalized L29 plus positive466minor proves source image equals ker L, hence PA0 source membership WITHOUT large sourceY certificate.','seconds':time.monotonic()-st};Path('work/5993_canonical_left_kernel466_29_matrix.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],report['input_bytes'],flush=True)
