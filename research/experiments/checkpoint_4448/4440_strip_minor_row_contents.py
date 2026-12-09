from pathlib import Path
import struct,io,json,math,time
from flint import fmpq_poly
st=time.monotonic();recs=[]
for case in range(4):
 f=io.BytesIO(Path('work/4437_minor_'+str(case)+'.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,n,nt=[r32()for _ in range(4)];assert n==39 and nt==0;A=[[fmpq_poly([])for j in range(n)]for i in range(n)];keys=[]
 for j in range(n):
  key,nr=r32(),r32();keys.append(key)
  for _ in range(nr):
   row,nn=r64(),r32();dd={}
   for _ in range(nn):
    e,ln=r32(),r32();dd[e]=int(f.read(ln))
   A[row][j]=fmpq_poly([dd.get(e,0)for e in range(max(dd)+1)])
 contents=[]
 for i in range(n):
  vals=[z for z in A[i]if z];h=vals[0]
  for z in vals[1:]:
   h=h.gcd(z)
   if h.degree()==0:break
  contents.append([str(c)for c in h.coeffs()])
  for j in range(n):A[i][j],rr=divmod(A[i][j],h);assert not rr
 p=Path('work/4440_minor_'+str(case)+'_row_primitive.bin')
 with p.open('wb')as g:
  g.write(struct.pack('<IIII',magic,0,n,0))
  for j in range(n):
   lc=math.lcm(*(int(c.denominator)for i in range(n)for c in A[i][j].coeffs()));entries={i:A[i][j]*lc for i in range(n)if A[i][j]};g.write(struct.pack('<II',keys[j],len(entries)))
   for row,z in entries.items():
    ts=[(e,int(c))for e,c in enumerate(z.coeffs())if c];g.write(struct.pack('<QI',row,len(ts)))
    for e,c in ts:
     ss=str(c).encode();g.write(struct.pack('<II',e,len(ss)));g.write(ss)
 bound=sum(max(A[i][j].degree()for i in range(n))for j in range(n));recs.append({'case':case,'removed_row_contents':contents,'new_degree_bound':bound});print('ROW_CONTENTS',case,bound,p.stat().st_size,time.monotonic()-st,flush=True)
Path('work/4440_row_content_data.json').write_text(json.dumps(recs,indent=2)+'\n')
