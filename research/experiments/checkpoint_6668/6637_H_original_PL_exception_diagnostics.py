"""Finite diagnostics only, never characteristic-zero necessity or rank bound."""
from pathlib import Path
import json,struct,time
from flint import nmod_mat
start=time.monotonic();data=Path('work/6635_original_twelve_H_PL_source.bin').read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B and(ns,nt)==(1665,3)
at=16;cols=[];keys=[];allrows=set()
for j in range(ns+nt):
 key,nr=struct.unpack_from('<II',data,at);at+=8;col={};keys.append(key)
 for _ in range(nr):
  word,nn=struct.unpack_from('<QI',data,at);at+=12;dd={};allrows.add(word)
  for _ in range(nn):
   e,nc=struct.unpack_from('<II',data,at);at+=8;c=int(data[at:at+nc]);at+=nc;assert e<256;dd[e]=c
  col[word]=dd
 cols.append(col)
assert at==len(data);rows=sorted(allrows);prime=1000000009
points=[('k2',2),('k3',3),('old_chart_minus_two',prime-2),('old_chart_minus_half',(-pow(2,-1,prime))%prime),('PB_bad_k7',7),('PB_bad_5k43',-43*pow(5,-1,prime)%prime)]
records=[]
for label,k in points:
 powers=[pow(k,e,prime)for e in range(256)]
 values=[{w:sum(c*powers[e]for e,c in dd.items())%prime for w,dd in col.items()}for col in cols]
 matrix=[[v.get(w,0)for w in rows]for v in values]
 rank=nmod_mat(matrix[:ns],prime).rank();aug=nmod_mat(matrix,prime).rank()
 r={'label':label,'prime':prime,'kappa_mod_prime':k,'source_rank_diagnostic':rank,'source_augmented_PL_rank_diagnostic':aug,'all_three_PL_membership_diagnostic':rank==aug};records.append(r);print('FINITE_ORIGINAL_H_PL_ONLY',r,time.monotonic()-start,flush=True)
Path('work/6637_H_original_PL_exception_diagnostics.json').write_text(json.dumps({'status':'FINITE_DIAGNOSTICS_ONLY_NOT_CHAR0_NECESSITY','records':records,'seconds':time.monotonic()-start},indent=2)+'\n')
