from pathlib import Path
import struct,json,time
from flint import nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();data=Path('work/5894_double_surface_conditional_708_plus9.bin').read_bytes();pos=0

def ui():
 global pos
 x=struct.unpack_from('<I',data,pos)[0];pos+=4;return x

def uq():
 global pos
 x=struct.unpack_from('<Q',data,pos)[0];pos+=8;return x
assert ui()==0x4153344B;ui();ns,nt=ui(),ui();prime=1009;vecs=[];rows=set();powers={}
for j in range(ns+nt):
 ui();v={}
 for i in range(ui()):
  row=uq();value=0
  for k in range(ui()):
   ex=ui();n=ui();c=int(data[pos:pos+n]);pos+=n
   if ex not in powers:powers[ex]=pow(8,ex&255,prime)*pow(9,(ex>>8)&255,prime)%prime
   value=(value+c*powers[ex])%prime
  v[row]=value;rows.add(row)
 vecs.append(v)
assert pos==len(data);rows=sorted(rows);Q=[[v.get(r,0)for r in rows]for v in vecs[:675]];pc=fmpq_mpoly_ctx.get(('k','tau'));meta=json.load(open('work/5900_conditional_parameter_module.json'));targets=[]
for tm in meta['targets']:
 co=[]
 for text in tm['linear_coefficients']:
  value=sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(a),prime)*pow(9,int(b),prime)for(a,b),c in fmpq_mpoly(text,pc).to_dict().items())%prime;co.append(value)
 targets.append([sum(co[j]*vecs[708+j].get(r,0)for j in range(9))%prime for r in rows])
r=nmod_mat(Q,prime).rank();aug=nmod_mat(Q+targets,prime).rank();print('NINE_Q675_PILOT3_GF_RANK',r,'AUG',aug,'PILOT_QONLY_KERNEL',r+3-aug,flush=True);Path('work/5942_nine_Q_only_pilot_linear_GF_profile.json').write_text(json.dumps({'status':'GF_POINT_ONLY_NOT_GENERIC_PROOF','source_rank':r,'augmented_rank':aug,'pilot_Q_only_kernel':r+3-aug,'seconds':time.monotonic()-st},indent=2)+'\n')
