"""Finite-guided actual residual source frame, never a rank upper-bound proof."""
from pathlib import Path
import hashlib,json,struct,time
from flint import nmod_mat
started=time.monotonic();path=Path('work/6614_H_708_parallel_unit_prefix_residual.bin');data=path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B and nt==3;pos=16;keys=[];records=[];cols=[];cost=[];allrows=set()
for j in range(ns+nt):
    key,nr=struct.unpack_from('<II',data,pos);pos+=8;begin=pos;col={};degree=0;terms=0
    for _ in range(nr):
        row,nn=struct.unpack_from('<QI',data,pos);pos+=12;dd={};allrows.add(row)
        for _ in range(nn):e,nc=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+nc]);pos+=nc;assert e<256;dd[e]=c;degree=max(degree,e);terms+=1
        col[row]=dd
    keys.append(key);records.append(struct.pack('<I',nr)+data[begin:pos]);cols.append(col);cost.append((degree,terms,nr))
assert pos==len(data);rows=sorted(allrows);order=sorted(range(ns),key=lambda j:(cost[j][0]//4,(keys[j]*2654435761)%4294967296,cost[j]));trials=[];frame=None
for prime,point in[(1000000007,8),(1000000009,3),(1000000007,2)]:
    powers=[pow(point,e,prime)for e in range(256)];values=[{r:sum(c*powers[e]for e,c in dd.items())%prime for r,dd in col.items()}for col in cols];R,rank=nmod_mat([[values[j].get(r,0)for j in order]for r in rows],prime).rref();selected=[order[next(j for j in range(ns)if R[i,j])]for i in range(rank)];T,r2=nmod_mat([[values[j].get(r,0)for r in rows]for j in selected],prime).rref();assert r2==rank;minor=[rows[next(j for j in range(len(rows))if T[i,j])]for i in range(rank)];A=nmod_mat([[values[j].get(r,0)for j in selected]for r in minor],prime);B=nmod_mat([[values[j].get(r,0)for j in range(ns,ns+nt)]for r in minor],prime);X=A.inv()*B;passed=nmod_mat([[values[j].get(r,0)for j in selected]for r in rows],prime)*X==nmod_mat([[values[j].get(r,0)for j in range(ns,ns+nt)]for r in rows],prime)
    trial={'prime':prime,'kappa_on_H':point,'residual_source_rank_diagnostic':rank,'all_residual_word_rows_target_membership_diagnostic':passed};trials.append(trial);print('FINITE_H_RESIDUAL_FRAME_ONLY',trial,flush=True)
    if passed and frame is None:frame=(selected,minor)
assert frame is not None;selected,minor=frame;out=Path('work/6626_H_original_PB_actual_frame.bin');included=selected+list(range(ns,ns+nt));outkeys=[keys[j]for j in included]
with out.open('wb')as f:
    f.write(struct.pack('<IIII',0x41533447,len(selected),len(rows),nt));f.write(struct.pack('<'+'I'*len(outkeys),*outkeys));f.write(struct.pack('<'+'Q'*len(minor),*minor))
    for j in included:f.write(records[j])
r={'status':'UNTRUSTED_FINITE_GUIDED_H_ORIGINAL_PB_ACTUAL_RESIDUAL_FRAME_NOT_MEMBERSHIP_PROOF','input_sha256':hashlib.sha256(data).hexdigest(),'matrix_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'selected_actual_residual_source_keys':[keys[j]for j in selected],'target_keys':keys[ns:],'all_residual_word_rows':rows,'minor_word_rows':minor,'sources':len(selected),'targets':nt,'source_count_before_selection':ns,'trials':trials,'matrix_bytes':out.stat().st_size,'scope':'Original L3 assumed; 258 exact known-unit prefix operations/source binding and all-row integer identities still required. No characteristic-zero upper rank or original B necessity concluded.','seconds':time.monotonic()-started};Path('work/6626_H_original_PB_actual_frame.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['sources'],len(rows),r['seconds'],flush=True)
