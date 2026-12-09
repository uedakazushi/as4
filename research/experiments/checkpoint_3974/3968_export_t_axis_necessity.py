from pathlib import Path
import json,gzip,struct,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3892_global_augmented_M4_data.json.gz').read_bytes()));C=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));polys=[]
for ss in D['source']+D['targets']:
 dd={}
 for m,c in fmpq_mpoly(ss,C).to_dict().items():
  if m[12]or m[13]:continue
  vk=sum(int(m[j])<<(4*j)for j in range(12));a=dd.setdefault(vk,{})
  a[int(m[14])]=a.get(int(m[14]),fmpq(0))+c
 dd={key:{e:c for e,c in terms.items()if c}for key,terms in dd.items()};polys.append({key:terms for key,terms in dd.items()if terms})
ns=len(D['source']);keep=[j for j,z in enumerate(polys[:ns])if z];allkeys=keep+list(range(ns,ns+3));path=Path('work/3968_t_axis_M4_ZZ.bin')
with path.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153345A,0,len(keep),3))
 for key in allkeys:
  dd=polys[key];den=1
  for terms in dd.values():
   for c in terms.values():den=math.lcm(den,int(c.denominator))
  f.write(struct.pack('<II',key,len(dd)))
  for vk,terms in dd.items():
   coeff=[0]*(max(terms)+1)
   for e,c in terms.items():coeff[e]=int(c.numerator)*(den//int(c.denominator))
   f.write(struct.pack('<QI',vk,len(coeff)))
   for c in coeff:f.write(struct.pack('<q',c))
print('T_AXIS_QQ_POLYNOMIAL_M4_EXPORT',len(keep),path.stat().st_size,time.monotonic()-st,flush=True)
