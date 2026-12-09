from pathlib import Path
import struct,json,time,math
from flint import nmod_mat
st=time.monotonic();p=Path('work/5894_double_surface_conditional_708_plus9.bin');data=p.read_bytes();pos=0

def ui():
 global pos
 v=struct.unpack_from('<I',data,pos)[0];pos+=4;return v

def uq():
 global pos
 v=struct.unpack_from('<Q',data,pos)[0];pos+=8;return v
assert ui()==0x4153344B;ui();ns,nt=ui(),ui();assert(ns,nt)==(708,9);keys=[];records=[];vectors=[];degrees=[];termsizes=[];rowkeys=set();prime=1009;at=(8,9);powers={}
for col in range(ns+nt):
 key=ui();start=pos;vec={};deg=0;termsize=0
 for i in range(ui()):
  row=uq();v=0
  for j in range(ui()):
   ex=ui();length=ui();co=int(data[pos:pos+length]);pos+=length;a,b=ex&255,(ex>>8)&255;assert not ex>>16;deg=max(deg,a+b);termsize+=1
   if ex not in powers:powers[ex]=pow(at[0],a,prime)*pow(at[1],b,prime)%prime
   v=(v+co*powers[ex])%prime
  vec[row]=v;rowkeys.add(row)
 keys.append(key);records.append(data[start:pos]);vectors.append(vec);degrees.append(deg);termsizes.append(termsize)
assert pos==len(data);rowkeys=sorted(rowkeys);assert len(rowkeys)==495;order=sorted(range(ns),key=lambda j:(degrees[j],termsizes[j],len(vectors[j]),j));AM=nmod_mat([[v.get(r,0)for r in rowkeys]for v in vectors[:ns]],prime);rank=AM.rank();assert rank==466
RM,rr=nmod_mat([[vectors[j].get(r,0)for j in order]for r in rowkeys],prime).rref();assert rr==466;source_indices=[order[next(j for j in range(ns)if RM[i,j])]for i in range(rr)];free_targets=[3,4,5,6,7,8];rhs_targets=[0,1,2];chosen=source_indices+[ns+j for j in free_targets];B=nmod_mat([[vectors[j].get(r,0)for r in rowkeys]for j in chosen],prime);R,r=B.rref();assert r==472;minor=[rowkeys[next(j for j in range(495)if R[i,j])]for i in range(r)];allcols=chosen+[ns+j for j in rhs_targets];assert len(allcols)==475;out=Path('work/5896_conditional472_matrix.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,472,495,3));f.write(struct.pack('<'+'I'*475,*(keys[j]for j in allcols)));f.write(struct.pack('<'+'Q'*472,*minor))
 for j in allcols:f.write(records[j])
meta={'status':'GF_SELECTED_CONDITIONAL_COMBINED_MEMBERSHIP_PROPOSAL_NOT_GENERIC_PROOF','prime':prime,'k':8,'tau':9,'source_rank_proposal':466,'combined_source_count':472,'all_degree4_rows':495,'source_indices':source_indices,'source_keys':[keys[j]for j in source_indices],'free_PL_target_indices':free_targets,'rhs_PL_target_indices':rhs_targets,'combined_column_keys':[keys[j]for j in chosen],'minor_rows':minor,'source_matrix_bytes':p.stat().st_size,'output_bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/5896_conditional472_matrix.json').write_text(json.dumps(meta,indent=2)+'\n');print(meta['status'],meta['output_bytes'],'seconds',meta['seconds'],flush=True)
s=Path('code/global_first_I_reconstruct_witness.cpp').read_text();s=s.replace('auto p=FFInt::p;static','auto p=FFInt::p;std::vector<FFInt>parameter{v[0],v[1],FFInt(0)};static').replace('powers[j][k-1]*v[j]','powers[j][k-1]*parameter[j]').replace('std::vector<FFInt>{v[0][j],v[1][j],v[2][j]}','std::vector<FFInt>{v[0][j],v[1][j]}').replace('{{6,8,49},{11,7,5}}','{{8,9},{27,7}}').replace('<<point[2]','<<"conditional"').replace('Reconstructor<Box>r(3,2,1,bb','Reconstructor<Box>r(2,2,1,bb').replace('a.to_string({"s","q","u"})','a.to_string({"k","tau"})');Path('work/5896_conditional_reconstruct.cpp').write_text(s)
