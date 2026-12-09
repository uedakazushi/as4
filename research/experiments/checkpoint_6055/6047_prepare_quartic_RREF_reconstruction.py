from pathlib import Path
import struct,json,time,math
from flint import nmod_mat,fmpq_mat
st=time.monotonic();data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16;cols=[];allrows=set();prime=1009;ev=[];qq=[]
for j in range(717):
 pos+=4;count=struct.unpack_from('<I',data,pos)[0];pos+=4;col={};point={}
 for _ in range(count):
  r,nt=struct.unpack_from('<QI',data,pos);pos+=12;terms={};value=0
  for _ in range(nt):e,ln=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+ln]);pos+=ln;terms[e]=c;value+=c*8**(e&255)*9**((e>>8)&255)
  col[r]=terms;point[r]=value;allrows.add(r)
 cols.append(col);qq.append(point);ev.append({r:v%prime for r,v in point.items()})
assert pos==len(data);rows=sorted(allrows);assert len(rows)==495;exps=[tuple((r>>(4*j))&15 for j in range(9))for r in rows];priority=json.load(open('work/6036_quadric_monomial_order_profiles.json'))['best']['variable_priority'];order=sorted(range(495),key=lambda i:(sum(exps[i]),tuple(-exps[i][j]for j in reversed(priority))),reverse=True);ids=json.load(open('work/5896_conditional472_matrix.json'))['source_indices'][:433];assert len(ids)==433 and all(j<675 for j in ids);R,rank=nmod_mat([[ev[j].get(rows[i],0)for i in order]for j in ids],prime).rref();assert rank==433;pividx=[order[next(i for i in range(495)if R[j,i])]for j in range(rank)];freeidx=[i for i in range(495)if i not in pividx];assert len(freeidx)==62;piv=[rows[i]for i in pividx];free=[rows[i]for i in freeidx]
lm2=json.load(open('work/6036_quadric_monomial_order_profiles.json'))['best']['leading_monomials'];cubic=json.load(open('work/6044_cubic_order_profile_inputs.json'));cr=cubic['records'][0];lm3=[cubic['monomials_degree3'][cr['pivot_monomial_indices'][i]]for i in cr['new_cubic_leading_positions']];new=[i for i,r in enumerate(pividx)if not any(all(a<=b for a,b in zip(l,exps[r]))for l in lm2+lm3)];assert len(new)==4
path=Path('work/6047_quartic_RREF433_62_matrix.bin')
with path.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,433,433,62));f.write(struct.pack('<'+'I'*495,*(list(range(433))+list(range(2000,2062)))));f.write(struct.pack('<'+'Q'*433,*range(433)))
 for r in piv+free:
  entries={i:cols[j][r]for i,j in enumerate(ids)if r in cols[j]};f.write(struct.pack('<I',len(entries)))
  for i,terms in sorted(entries.items()):
   f.write(struct.pack('<QI',i,len(terms)))
   for e,c in sorted(terms.items()):s=str(c).encode();f.write(struct.pack('<II',e,len(s)));f.write(s)
MM=nmod_mat([[ev[j].get(r,0)for r in piv]for j in ids],prime);BB=nmod_mat([[ev[j].get(r,0)for r in free]for j in ids],prime);W=MM.solve(BB);subset=[]
for i in new:
 nonzero=[q for q in range(62)if W[i,q]];assert nonzero
 for at in[0,31,61]:
  q=min(nonzero,key=lambda q:abs(q-at));index=433*q+i
  if index not in subset:subset.append(index)
Path('work/6047_quartic_profile_indices.txt').write_text('\n'.join(map(str,subset))+'\n');full=[433*q+i for q in range(62)for i in new];assert len(full)==248;Path('work/6047_quartic_full248_indices.txt').write_text('\n'.join(map(str,full))+'\n')
gg=[math.gcd(*qq[j].values())for j in ids];QA=fmpq_mat([[qq[j].get(r,0)//g for r in piv]for j,g in zip(ids,gg)]);QB=fmpq_mat([[qq[j].get(r,0)//g for r in free]for j,g in zip(ids,gg)]);QW=QA.solve(QB);assert fmpq_mat([[qq[j].get(r,0)for r in piv]for j in range(675)])*QW==fmpq_mat([[qq[j].get(r,0)for r in free]for j in range(675)])
report={'status':'QUARTIC_RREF_TRANSPOSE_INPUT_ALL675_QQ_POINT_CONTROL_ONLY_NOT_GENERIC_PROOF','variable_priority':priority,'source_Q_quadratic_indices':ids,'all_monomial_keys':rows,'all_monomial_exponents':exps,'pivot_monomial_indices':pividx,'free_monomial_indices':freeidx,'new_quartic_leading_positions':new,'full248_output_indices':full,'profile_output_indices':subset,'QQ_point_all675_sources_checked':True,'point':[8,9],'prime':prime,'input_bytes':path.stat().st_size,'seconds':time.monotonic()-st};Path('work/6047_quartic_RREF_input.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'newquartics',len(new),'outputs',len(full),'seconds',report['seconds'],flush=True)
