from pathlib import Path
import json,struct,itertools,time,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
st=time.monotonic();model=json.load(open('work/6029_saturated_integer_low_degree_quadric_frame.json'));ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(9))+('k','tau'));W=ctx.gens()[:9];Q=[fmpq_mpoly(s,ctx)for s in model['quadrics']];records=[];vectors=[];degrees=[];sizes=[];rowset=set();prime=1009

def encode(pol):
 col={}
 for ex,c in pol.to_dict().items():assert sum(ex[:9])==4 and c.denominator==1;row=sum(int(e)<<(4*j)for j,e in enumerate(ex[:9]));col.setdefault(row,{})[int(ex[9])|(int(ex[10])<<8)]=int(c)
 bs=bytearray(struct.pack('<I',len(col)))
 for row,dd in sorted(col.items()):
  bs+=struct.pack('<QI',row,len(dd))
  for e,c in sorted(dd.items()):s=str(c).encode();bs+=struct.pack('<II',e,len(s))+s
 return bytes(bs)

def parse_records(path,magic_expected,header_skip):
 data=Path(path).read_bytes();magic,n,nr,nt=struct.unpack_from('<IIII',data);assert magic==magic_expected;pos=16+header_skip(n,nr,nt);out=[]
 for j in range((n+nt)if magic==0x41533447 else(nr+nt)):
  if magic==0x4153344B:pos+=4
  start=pos;count=struct.unpack_from('<I',data,pos)[0];pos+=4
  for _ in range(count):
   row,terms=struct.unpack_from('<QI',data,pos);pos+=12
   for _ in range(terms):e,ln=struct.unpack_from('<II',data,pos);pos+=8+ln
  out.append(data[start:pos])
 assert pos==len(data);return out
old=parse_records('work/5894_double_surface_conditional_708_plus9.bin',0x4153344B,lambda n,nr,nt:0);direct=parse_records('work/6010_direct_A0_basis466.bin',0x41533447,lambda n,nr,nt:4*(n+nt)+8*n)
records=[encode(q*W[i]*W[j])for q in Q for i in range(9)for j in range(i,9)]+old[675:708]+[direct[-1]];assert len(records)==709
for bs in records:
 pos=0;count=struct.unpack_from('<I',bs,pos)[0];pos+=4;v={};degree=0;termsize=0
 for _ in range(count):
  r,nn=struct.unpack_from('<QI',bs,pos);pos+=12;value=0
  for _ in range(nn):
   e,ln=struct.unpack_from('<II',bs,pos);pos+=8;c=int(bs[pos:pos+ln]);pos+=ln;value=(value+c*pow(8,e&255,prime)*pow(9,(e>>8)&255,prime))%prime;degree=max(degree,(e&255)+((e>>8)&255));termsize+=1
  v[r]=value;rowset.add(r)
 assert pos==len(bs);vectors.append(v);degrees.append(degree);sizes.append(termsize)
rows=sorted(rowset);assert len(rows)==495;order=sorted(range(708),key=lambda j:(degrees[j],sizes[j],len(vectors[j]),j));R,rank=nmod_mat([[vectors[j].get(r,0)for j in order]for r in rows],prime).rref();assert rank==466;ids=[order[next(j for j in range(708)if R[i,j])]for i in range(rank)];RM,rr=nmod_mat([[vectors[j].get(r,0)for r in rows]for j in ids],prime).rref();assert rr==466;piv=[rows[next(i for i in range(495)if RM[j,i])]for j in range(rr)];out=Path('work/6031_short_Q_direct_A0_basis466.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x41533447,466,495,1));f.write(struct.pack('<'+'I'*467,*(ids+[2000])));f.write(struct.pack('<'+'Q'*466,*piv))
 for j in ids+[708]:f.write(records[j])
report={'status':'EXACT_EQUIVALENT_SHORT_Q_SOURCE_INPUT_POINT_BASIS_SELECTION_NOT_MEMBERSHIP_PROOF','source_indices':ids,'pivot_rows':piv,'point':[8,9],'prime':prime,'positive_point_rank':rank,'new_Q_source_count':sum(j<675 for j in ids),'Phi_source_count':sum(j>=675 for j in ids),'input_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'input_bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/6031_short_Q_direct_A0_basis466.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'Qcolumns',report['new_Q_source_count'],'Pfcolumns',report['Phi_source_count'],'seconds',report['seconds'],flush=True)
