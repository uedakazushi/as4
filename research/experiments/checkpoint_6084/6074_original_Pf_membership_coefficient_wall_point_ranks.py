from pathlib import Path
import json,struct,time
from flint import nmod_mat,fmpz_mpoly_ctx,fmpz_mpoly
start=time.monotonic();data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=16;columns=[];allrows=set()
for j in range(717):
 pos+=4;count=struct.unpack_from('<I',data,pos)[0];pos+=4;col={}
 for _ in range(count):
  row,nt=struct.unpack_from('<QI',data,pos);pos+=12;dd={};allrows.add(row)
  for _ in range(nt):
   e,ln=struct.unpack_from('<II',data,pos);pos+=8;dd[e]=int(data[pos:pos+ln]);pos+=ln
  col[row]=dd
 columns.append(col)
assert pos==len(data);rows=sorted(allrows);where={r:i for i,r in enumerate(rows)};prime=1009;pc=fmpz_mpoly_ctx.get(('k','tau'));a0=[fmpz_mpoly(c,pc)for c in json.load(open('work/5900_conditional_parameter_module.json'))['targets'][0]['linear_coefficients']];reports=[]
for k,t in[(8,9),(8,893),(27,28**2*pow(27,-1,prime)%prime),(8,2),(8,275)]:
 powers={};A=[]
 for col in columns:
  v=[0]*len(rows)
  for r,dd in col.items():
   co=0
   for e,c in dd.items():
    if e not in powers:powers[e]=pow(k,e&255,prime)*pow(t,(e>>8)&255,prime)%prime
    co+=c*powers[e]
   v[where[r]]=co%prime
  A.append(v)
 target=[sum(int(c(k,t))*A[708+j][i]for j,c in enumerate(a0))%prime for i in range(len(rows))];rankq=nmod_mat(A[:675],prime).rank();rankpf=nmod_mat(A[:708],prime).rank();ranktarget=nmod_mat(A[:708]+[target],prime).rank();rankallpw=nmod_mat(A,prime).rank();r={'point':[k,t],'Q_rank':rankq,'original_Q_Pf33_rank':rankpf,'with_PA0_rank':ranktarget,'with_all9_Pw_rank':rankallpw};reports.append(r);print(r,flush=True)
report={'status':'FINITE_POINT_ORIGINAL_PF_TARGET_RANK_CONTROLS_NOT_GENERIC_MEMBERSHIP_PROOF','prime':prime,'records':reports,'seconds':time.monotonic()-start};Path('work/6074_original_Pf_membership_coefficient_wall_point_ranks.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
