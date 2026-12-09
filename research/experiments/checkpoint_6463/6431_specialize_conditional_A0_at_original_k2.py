from pathlib import Path
import struct,json,math,hashlib,time
from flint import fmpz_poly
st=time.monotonic();src='work/6348_conditional_additional_L_module.bin';raw=Path(src).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B and(ns,nt)==(708,3);at=16;normalizers=[];out='work/6431_conditional_original_k2_three_A.bin'
with open(out,'wb')as f:
 f.write(struct.pack('<IIII',magic,0,ns,nt))
 for j in range(ns+nt):
  key,nr=struct.unpack_from('<II',raw,at);at+=8;col={}
  for _ in range(nr):
   word,nn=struct.unpack_from('<QI',raw,at);at+=12;dd={}
   for _ in range(nn):
    ex,l=struct.unpack_from('<II',raw,at);at+=8;c=int(raw[at:at+l]);at+=l;assert ex>>16==0;dd[ex>>8]=dd.get(ex>>8,0)+c*2**(ex&255)
   p=fmpz_poly([dd.get(i,0)for i in range(max(dd,default=-1)+1)])
   if p:col[word]=p
  content=math.gcd(*(abs(int(c))for p in col.values()for c in p if c))if col else 1;power=min((i for p in col.values()for i,c in enumerate(p)if c),default=0);normalizers.append({'key':key,'integer_content':str(content),'tau_power':power});f.write(struct.pack('<II',key,len(col)))
  for word,p in sorted(col.items()):
   terms=[(i-power,int(c)//content)for i,c in enumerate(p)if c];f.write(struct.pack('<QI',word,len(terms)))
   for i,c in terms:s=str(c).encode();assert i<256;f.write(struct.pack('<II',i<<8,len(s)));f.write(s)
assert at==len(raw);r={'status':'CONDITIONAL_ON_ORIGINAL_L3_EXACT_K2_SOURCE_AND_THREE_ADDITIONAL_PA_TARGETS_ONLY_NOT_NECESSITY','parent_sha256':hashlib.sha256(raw).hexdigest(),'output_sha256':hashlib.sha256(Path(out).read_bytes()).hexdigest(),'source_count':ns,'target_count':nt,'normalizers':normalizers,'scope':'Every removed factor is nonzero QQ or original tau unit; fresh nine-space original embedding binding still required.','seconds':time.monotonic()-st};Path('work/6431_conditional_k2_A_input.json').write_text(json.dumps(r,indent=2)+'\n');print({k:v for k,v in r.items()if k!='normalizers'},flush=True)
