from pathlib import Path
import struct,gzip,json,math,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(gzip.decompress(Path('work/3892_global_augmented_M4_data.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
with Path('work/3906_global_M4_ZZ.bin').open('wb')as out:
 out.write(struct.pack('<IIII',0x4153344A,0,len(D['source']),3))
 for key,ss in enumerate(D['source']+D['targets']):
  dd=fmpq_mpoly(ss,ctx).to_dict();den=1
  for c in dd.values():den=math.lcm(den,int(c.denominator))
  groups={}
  for m,c in dd.items():
   vk=sum(int(m[j])<<(4*j)for j in range(12));e=sum(int(m[12+j])<<(8*j)for j in range(3));co=int(c.numerator)*(den//int(c.denominator));assert abs(co)<2**63;groups.setdefault(vk,[]).append((e,co))
  out.write(struct.pack('<II',key,len(groups)))
  for vk,cs in groups.items():
   out.write(struct.pack('<QI',vk,len(cs)))
   for e,c in cs:out.write(struct.pack('<Iq',e,c))
print('EXACT_GLOBAL_M4_ZZ_EXPORTED',time.monotonic()-st,flush=True)
