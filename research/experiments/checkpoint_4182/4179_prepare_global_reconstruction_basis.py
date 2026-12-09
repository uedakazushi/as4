from pathlib import Path
import struct,json,time,hashlib
from flint import nmod_mat
st=time.monotonic();path=Path('work/4177_global_invariant_primitive_state.bin');f=path.open('rb');rd=lambda:struct.unpack('<I',f.read(4))[0];magic,unused,ns,nt=[rd()for _ in range(4)];assert magic==0x4153344B and ns==837 and nt==2;prime=1000000007;point=[6,8,49];powers=[[pow(v,e,prime)for e in range(256)]for v in point];keys=[];entries=[];values=[];costs=[];allrows=set();maxbits=0
for j in range(ns+nt):
 key,n=rd(),rd();keys.append(key);es=[];vs={};terms=0;maxdegree=0
 for i in range(n):
  row=struct.unpack('<Q',f.read(8))[0];nn=rd();start=f.tell();value=0;degree=0
  for k in range(nn):
   ex=rd();length=rd();co=int(f.read(length));maxbits=max(maxbits,abs(co).bit_length());a,b,c=ex&255,(ex>>8)&255,(ex>>16)&255;degree=max(degree,a+b+c);value=(value+(co%prime)*powers[0][a]*powers[1][b]*powers[2][c])%prime
  end=f.tell();es.append((row,nn,start,end-start,degree));vs[row]=value;terms+=nn;maxdegree=max(maxdegree,degree);allrows.add(row)
 entries.append(es);values.append(vs);costs.append((maxdegree,terms,n,key))
 if j%100==0:print('GLOBAL_QQ_STATE_NUMERIC_INDEX',j,'terms',terms,'degree',maxdegree,'seconds',time.monotonic()-st,flush=True)
assert not f.read();rows=sorted(allrows);order=sorted(range(ns),key=lambda j:costs[j]);M=nmod_mat([[values[j].get(r,0)for j in order]for r in rows],prime);R,rank=M.rref();assert rank==304;cp=[next(j for j in range(ns)if R[i,j])for i in range(rank)];basis=[order[j]for j in cp]
rowcost={r:[0,0]for r in rows}
for j in basis:
 for r,n,start,length,degree in entries[j]:rowcost[r][0]=max(rowcost[r][0],degree);rowcost[r][1]+=n
rorder=sorted(rows,key=lambda r:(*rowcost[r],r));MT=nmod_mat([[values[j].get(r,0)for r in rorder]for j in basis],prime);RT,rk=MT.rref();assert rk==rank;rp=[next(j for j in range(len(rows))if RT[i,j])for i in range(rank)];minorrows=[rorder[j]for j in rp];A=nmod_mat([[values[j].get(r,0)for j in basis]for r in minorrows],prime);det=int(A.det());assert det;rhs=nmod_mat([[values[j].get(r,0)for j in range(ns,ns+nt)]for r in minorrows],prime);sol=A.solve(rhs)
for r in rows:
 for k in range(nt):assert sum(values[j].get(r,0)*int(sol[i,k])for i,j in enumerate(basis))%prime==values[ns+k].get(r,0)
selected=basis+list(range(ns,ns+nt));out=Path('work/4179_global_reconstruction_basis.bin')
with out.open('wb')as o:
 o.write(struct.pack('<IIII',0x41533447,rank,len(rows),nt))
 for j in selected:o.write(struct.pack('<I',keys[j]))
 for r in minorrows:o.write(struct.pack('<Q',r))
 for j in selected:
  o.write(struct.pack('<I',len(entries[j])))
  for r,n,start,length,degree in entries[j]:
   o.write(struct.pack('<QI',r,n));f.seek(start);o.write(f.read(length))
metadata={'status':'GF_ONLY_LOW_DEGREE_MATROID_BASIS_PROPOSAL_NO_MEMBERSHIP_PROOF','invariant_parameters':['s=xy','q=x³','u=t²'],'QQ_unit_prefix_pivots':828,'source_state':str(path),'source_state_sha256':hashlib.file_digest(path.open('rb'),'sha256').hexdigest(),'prime':prime,'point':point,'numerical_rank':rank,'all_residual_rows':len(rows),'source_basis_keys':[keys[j]for j in basis],'target_keys':keys[ns:],'minor_row_keys':minorrows,'minor_determinant':det,'source_basis_costs':[costs[j]for j in basis],'coefficient_max_bits':maxbits,'selected_binary_bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/4179_global_reconstruction_basis.json').write_text(json.dumps(metadata,indent=2)+'\n');print('GF_GLOBAL_LOW_DEGREE_BASIS_AND_ALLROW_TARGET_MATCH',rank,len(rows),det,maxbits,out.stat().st_size,time.monotonic()-st,flush=True)
