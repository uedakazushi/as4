from pathlib import Path
import json,gzip,struct,mmap,time,sys
from flint import fmpq
source=Path('work/3525_first_form_global_polynomial_unit_pivots.py').read_text();exec(compile(source[:source.index('Pf=[pf')],'original_global_N_for_quadric_targets','exec'))
Qpath=Path('work/3491_global_QQ_low_quadrics_d2.json.gz');Qpath=Qpath if Qpath.exists()else Path('research/experiments/checkpoint_3498/3491_global_QQ_low_quadrics_d2.json.gz');Q=json.loads(gzip.decompress(Qpath.read_bytes()));assert len(Q['rows'])==183;src=Path('work/3535_full_global_M5.bin');dest=Path('work/3544_raw_Pf_linear_and_quadric_targets.bin');vc=[0,5,2,1,3,4,1,0,5,2,4,3]
with src.open('rb')as inp,mmap.mmap(inp.fileno(),0,access=mmap.ACCESS_READ)as mm:
 magic,prime,ns,nt=struct.unpack_from('<IIII',mm,0);assert magic==0x4153344D and prime==p and ns==5940;pos=16
 for j in range(ns):
  key,n=struct.unpack_from('<II',mm,pos);pos+=8
  for _ in range(n):terms=struct.unpack_from('<I',mm,pos+8)[0];pos+=12+8*terms
 out=dest.open('wb');out.write(struct.pack('<IIII',magic,prime,ns,183));out.write(mm[16:pos])
print('RAW_ALL5940_SOURCE_BYTES_COPIED',pos-16,time.monotonic()-st,flush=True)
P=pf(tuple(range(6)));par=ctx.gens()[12:];pm=[par[0]**a*par[1]**b*par[2]**c for a,b,c in Q['parameter_monomials']];n=len(pm);weights=[];targets_terms=0;entries=0
for i,row in enumerate(Q['rows']):
 qq=zero
 for j,(a,b)in enumerate(Q['coordinate_monomials']):
  coef=zero
  for k,mon in enumerate(pm):
   if row[j*n+k]!='0':coef+=nmod_mpoly(row[j*n+k],ctx)*mon
  qq+=coef*v[a]*v[b]
 ws={(sum(int(m[j])*vc[j]for j in range(12))+2*int(m[12])+4*int(m[13])+3*int(m[14]))%6 for m in qq.monoms()};assert len(ws)==1;weight=(ws.pop()+3)%6;weights.append(weight);q=P*qq;groups={}
 for m,c in q.to_dict().items():
  assert sum(m[:12])==5;vk=sum(int(m[j])<<(4*j)for j in range(12));pk=int(m[12])|(int(m[13])<<8)|(int(m[14])<<16);groups.setdefault(vk,[]).append((pk,int(c)))
 out.write(struct.pack('<II',100000+i,len(groups)));buf=bytearray()
 for vk,terms in groups.items():buf.extend(struct.pack('<QI',vk,len(terms)));buf.extend(b''.join(struct.pack('<II',pk,c)for pk,c in terms));entries+=1;targets_terms+=len(terms)
 out.write(buf)
 if i%30==0:print('QUADRIC_TARGET_EXPORTED',i+1,'parameter_terms',targets_terms,'seconds',time.monotonic()-st,flush=True)
out.close();report={'status':'GF_EXACT_ORIGINAL_P_TIMES183_CANDIDATE_QUADRIC_TARGETS_NOT_NECESSITY_PROOF','prime':p,'source_columns':5940,'quadric_targets':183,'target_weights':weights,'target_weight_counts':{str(w):weights.count(w)for w in range(6)},'target_matrix_entries':entries,'target_parameter_terms':targets_terms,'bytes':dest.stat().st_size,'seconds':time.monotonic()-st};Path('work/3544_quadric_target_export_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
