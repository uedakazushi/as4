from pathlib import Path
import struct,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=0

def ui():
 global pos
 v=struct.unpack_from('<I',data,pos)[0];pos+=4;return v

def uq():
 global pos
 v=struct.unpack_from('<Q',data,pos)[0];pos+=8;return v
assert ui()==0x4153344B;ui();ns,nt=ui(),ui();cols=[];allrows=set()
for j in range(ns+nt):
 ui();col={}
 for i in range(ui()):
  row=uq();dd={}
  for n in range(ui()):
   ex=ui();length=ui();c=int(data[pos:pos+length]);pos+=length;dd[ex]=c
  col[row]=dd;allrows.add(row)
 cols.append(col)
assert pos==len(data);allrows=sorted(allrows);meta=json.load(open('work/5896_conditional472_matrix.json'));chosen=meta['source_indices'];lm=json.load(open('work/5900_conditional_parameter_module.json'));pc=fmpq_mpoly_ctx.get(('k','tau'));A0=[fmpq_mpoly(p,pc)for p in lm['targets'][0]['linear_coefficients']];prime=1009;out=[]
for kval,tval in[(8,9),(8,7),(8,11),(8,13),(27,9),(2,7)]:
 powers={};vectors=[]
 for col in cols:
  v=[]
  for row in allrows:
   value=0
   for ex,c in col.get(row,{}).items():
    if ex not in powers:powers[ex]=pow(kval,ex&255,prime)*pow(tval,(ex>>8)&255,prime)%prime
    value=(value+c*powers[ex])%prime
   v.append(value)
  vectors.append(v)
 ac=[]
 for p in A0:ac.append(sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(kval,int(a),prime)*pow(tval,int(b),prime)for(a,b),c in p.to_dict().items())%prime)
 target=[sum(ac[j]*vectors[708+j][i]for j in range(9))%prime for i in range(495)];source=vectors[:708];selected=[vectors[j]for j in chosen];combined=selected+[vectors[708+j]for j in range(3,9)];row={'k':kval,'tau':tval,'source708_rank':nmod_mat(source,prime).rank(),'source708_plus_PA0_rank':nmod_mat(source+[target],prime).rank(),'selected466_rank':nmod_mat(selected,prime).rank(),'selected466_plus_PA0_rank':nmod_mat(selected+[target],prime).rank(),'combined472_rank':nmod_mat(combined,prime).rank(),'combined472_plus_Pw0_rank':nmod_mat(combined+[vectors[708]],prime).rank()};out.append(row);print(row,flush=True)
Path('work/5981_audit_primary_source_ranks.json').write_text(json.dumps({'status':'FINITE_PRIME_POINT_AUDIT_ONLY_NOT_GENERIC_PROOF','prime':prime,'records':out,'seconds':time.monotonic()-st},indent=2)+'\n')
