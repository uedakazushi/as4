from pathlib import Path
import json,pickle,struct,hashlib,time,sys
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
st=time.monotonic();prime=1048573;source=Path('work/3592_raw_source_p1048573.bin').read_bytes();magic,p,ns,nt=struct.unpack_from('<IIII',source);assert(magic,p,ns,nt)==(0x4153344D,prime,5940,78);at=16
for j in range(ns):
 key,n=struct.unpack_from('<II',source,at);at+=8;assert key==j
 for k in range(n):
  vk,nc=struct.unpack_from('<QI',source,at);at+=12+8*nc
cache=pickle.load(open('work/3592_exact_QQ_raw_Pf_cache.pickle','rb'));ip=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');assert cache['input_sha256']==hashlib.sha256(ip.read_bytes()).hexdigest();D=json.loads(ip.read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();zero=ctx.constant(0);pd={}
for vk,vals in cache['P'].items():
 for pk,num,den in vals:pd[tuple((vk>>(4*i))&15 for i in range(12))+(pk&255,(pk>>8)&255,(pk>>16)&255)]=fmpq(num,den)
P=ctx.from_dict(pd);targets=[P*sum((fmpq_mpoly(c,ctx)*g[k]for k,c in enumerate(row)),zero)*g[11]for row in D['linear_rows']];out=Path(sys.argv[1])if len(sys.argv)>1 else Path('work/3634_directed_PLv11_p1048573.bin')
with out.open('wb')as f:
 f.write(struct.pack('<IIII',magic,p,ns,3));f.write(source[16:at])
 for j,q in enumerate(targets):
  dic={}
  for m,c in q.to_dict().items():
   vk=sum(int(m[i])<<(4*i)for i in range(12));pk=int(m[12])|(int(m[13])<<8)|(int(m[14])<<16);dic.setdefault(vk,[]).append((pk,int(c.numerator)*pow(int(c.denominator),-1,p)%p))
  f.write(struct.pack('<II',100000+j,len(dic)))
  for vk,vals in dic.items():f.write(struct.pack('<QI',vk,len(vals)));f.write(b''.join(struct.pack('<II',pk,c)for pk,c in vals))
R={'status':'EXACT_QQ_TARGETS_EXPORTED_MOD_PRIME','prime':p,'sources':ns,'targets':'P*L_j*v11 for j0,1,2; literal known family linear_rows','target_terms':[len(q.to_dict())for q in targets],'target_parameter_degrees':[max(sum(m[12:])for m in q.monoms())for q in targets],'input_sha256':cache['input_sha256'],'bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/3634_directed_export_report.json').write_text(json.dumps(R,indent=2,default=int)+'\n');print(R,flush=True)
