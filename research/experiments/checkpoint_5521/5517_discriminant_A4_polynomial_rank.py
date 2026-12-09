from pathlib import Path
exec(Path('work/5515_discriminant_adapted_exact_A4.py').read_text().rsplit("exec(Path('work/5512_",1)[0])
exec(Path('work/5512_K_deformation_discriminant_normalized_exact_A4.py').read_text().split('G=GG')[1].split('rows=[]')[0].join(['G=GG','']))
import math,struct
from flint import fmpq
# Clear all original Gaussian denominators per relation and primitive real gcd.
prels=[]
for row in rels:
 den=fmpq_poly([1])
 for v in row:den=den*(v.d//den.gcd(v.d))
 pairs=[(v.a*(den//v.d),v.b*(den//v.d))for v in row];common=fmpq_poly()
 for a,b in pairs:common=common.gcd(a).gcd(b)
 pairs=[(a//common,b//common)for a,b in pairs];dd=1
 for a,b in pairs:
  for poly in[a,b]:
   for c in poly.coeffs():dd=math.lcm(dd,int(c.denominator))
 prels.append([(a*dd,b*dd)for a,b in pairs])
vecs=[]
for rel in prels:
 for shift in [0,1,2]:
  for a in range(4):
   for b in range(4):
    v={}
    for ab,(re,im)in enumerate(rel):
     ix=(16*ab+4*a+b)if shift==0 else(64*a+4*ab+b)if shift==1 else(64*a+16*b+ab)
     if re:v[ix]=re
     if im:v[ix+256]=im
    vecs.append(v)
    vv={}
    for ix,c in v.items():vv[(ix+256)%512]=c if ix<256 else-c
    vecs.append(vv)
path=Path('work/5517_A4_realified_source.bin')
with path.open('wb')as out:
 w32=lambda v:out.write(struct.pack('<I',v));w64=lambda v:out.write(struct.pack('<Q',v));w32(0x41533453);w32(0);w32(len(vecs));w32(0)
 for j,v in enumerate(vecs):
  w32(j);w32(len(v))
  for ix,poly in v.items():
   w64(ix);cs=[str(int(c))for c in poly.coeffs()];txt=(str(len(cs))+'  '+' '.join(cs)).encode();w32(len(txt));out.write(txt)
print('REALIFIED_EXACT_A4_SOURCES_READY',len(vecs),path.stat().st_size,time.monotonic()-st,flush=True)
