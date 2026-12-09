"""Choose actual columns on a modular image of an outstanding QQ factor.
All ranks/membership here are finite diagnostics, not characteristic-zero proof.
"""
from pathlib import Path
import hashlib,json,struct,time
from flint import fmpz_poly,nmod_poly,nmod_mat
started=time.monotonic();path=Path('work/6634_full_H_inherit_258_residual.bin');data=path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B and nt==3
pos=16;keys=[];records=[];cols=[];cost=[];allrows=set()
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',data,pos);pos+=8;begin=pos;col={};degree=0;terms=0
 for _ in range(nr):
  row,nn=struct.unpack_from('<QI',data,pos);pos+=12;dd={};allrows.add(row)
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+nc]);pos+=nc;assert e<256;dd[e]=c;degree=max(degree,e);terms+=1
  col[row]=dd
 keys.append(key);records.append(struct.pack('<I',nr)+data[begin:pos]);cols.append(col);cost.append((degree,terms,nr))
assert pos==len(data);rows=sorted(allrows);factors=json.load(open('work/6633_H_PB_remaining_bad_factorization.json'))['factors'];prime=1000000007;points=[]
for factor in factors:
 q=fmpz_poly(list(map(int,factor['coefficients'])));_,fac=nmod_poly(list(q),prime).factor()
 roots=[int((-f[0]/f[1]))%prime for f,e in fac if f.degree()==1]
 if roots:points.append((factor['degree'],roots[0]))
 else:print('NO_MODULAR_LINEAR_ROOT',factor['degree'],prime,flush=True)
trials=[];frame=None
for degree,point in sorted(points,reverse=True):
 powers=[pow(point,e,prime)for e in range(256)]
 values=[{r:sum(c*powers[e]for e,c in dd.items())%prime for r,dd in col.items()}for col in cols]
 order=sorted(range(ns),key=lambda j:cost[j])
 R,rank=nmod_mat([[values[j].get(r,0)for j in order]for r in rows],prime).rref()
 selected=[order[next(j for j in range(ns)if R[i,j])]for i in range(rank)]
 T,r2=nmod_mat([[values[j].get(r,0)for r in rows]for j in selected],prime).rref();assert r2==rank
 minor=[rows[next(j for j in range(len(rows))if T[i,j])]for i in range(rank)]
 M=nmod_mat([[values[j].get(r,0)for j in selected]for r in minor],prime)
 N=nmod_mat([[values[j].get(r,0)for j in range(ns,ns+nt)]for r in minor],prime)
 X=M.inv()*N
 passed=nmod_mat([[values[j].get(r,0)for j in selected]for r in rows],prime)*X==nmod_mat([[values[j].get(r,0)for j in range(ns,ns+nt)]for r in rows],prime)
 trial={'prime':prime,'kappa_on_H':point,'outstanding_QQ_factor_degree':degree,'source_rank_diagnostic':rank,'all237_target_membership_diagnostic':passed};trials.append(trial);print('FINITE_BAD_FACTOR_H_PB_ONLY',trial,time.monotonic()-started,flush=True)
 if passed and rank==208 and frame is None:frame=(selected,minor)
assert frame is not None;selected,minor=frame;out=Path('work/6647_H_low_cost_bad_factor_actual_PB_frame.bin');included=selected+list(range(ns,ns+nt));outkeys=[keys[j]for j in included]
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,len(selected),len(rows),nt));f.write(struct.pack('<'+'I'*len(outkeys),*outkeys));f.write(struct.pack('<'+'Q'*len(minor),*minor))
 for j in included:f.write(records[j])
r={'status':'UNTRUSTED_BAD_FACTOR_FINITE_GUIDED_ACTUAL_PB_FRAME','input_sha256':hashlib.sha256(data).hexdigest(),'matrix_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'selected_actual_residual_source_keys':[keys[j]for j in selected],'target_keys':keys[ns:],'all_residual_word_rows':rows,'minor_word_rows':minor,'sources':len(selected),'targets':nt,'source_count_before_selection':ns,'trials':trials,'seconds':time.monotonic()-started}
Path('work/6647_H_low_cost_bad_factor_actual_PB_frame.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
