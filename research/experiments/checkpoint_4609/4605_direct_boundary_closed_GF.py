from pathlib import Path
import json,struct,io,time
from flint import fmpq,nmod_mat
st=time.monotonic();prime=1000000007;out=[]
for tag in ['zero','one']:
 f=io.BytesIO(Path('work/4602_boundary_'+tag+'/M4_input.bin').read_bytes());r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];magic,_,ns,nt=[r32()for _ in range(4)];assert magic==0x4153344c and ns==1035 and nt==0;cols=[];keys=[];rowset=set()
 for _ in range(ns):
  key,nn=r32(),r32();col={}
  for _ in range(nn):
   row,kk=r64(),r32();cs={}
   for _ in range(kk):e,ln=r32(),r32();cs[e]=int(f.read(ln))
   col[row]=cs;rowset.add(row)
  cols.append(col);keys.append(key)
 assert not f.read();rows=sorted(rowset);assert len(rows)==330
 for value in ['0','1','-1','2','3','5/3','7']:
  v=fmpq(value);a=int(v.numerator)*pow(int(v.denominator),-1,prime)%prime;actual=[{row:sum(c*pow(a,e,prime)for e,c in cs.items())%prime for row,cs in col.items()}for col in cols];M=nmod_mat([[col.get(row,0)for col in actual]for row in rows],prime);R,rank=M.rref();rec={'chart':tag,'n':value,'prime':prime,'rank_GF_only':rank,'status':'GF_DISCOVERY_ONLY'}
  if rank==330:
   piv=[next(j for j in range(ns)if R[i,j])for i in range(rank)];det=int(nmod_mat([[M[i,j]for j in piv]for i in range(330)],prime).det());assert det;rec.update(positive_full330_minor_sources=[keys[j]for j in piv],monomial_rows=rows,minor_determinant=det)
  out.append(rec);Path('work/4605_direct_boundary_closed_GF.json').write_text(json.dumps(out,indent=2)+'\n');print('GF_DIRECT_BOUNDARY',tag,value,rank,time.monotonic()-st,flush=True)
