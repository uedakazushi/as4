from pathlib import Path
import json,itertools,functools,sys,time,pickle,hashlib,struct
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code');from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();p=int(sys.argv[1]);assert 2<p<2**32;outpath=Path(sys.argv[2]);ip=Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');sha=hashlib.sha256(ip.read_bytes()).hexdigest();cache=Path('work/3592_exact_QQ_raw_Pf_cache.pickle')
if cache.exists():
 data=pickle.loads(cache.read_bytes());assert data['input_sha256']==sha
else:
 D=json.loads(ip.read_text());ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),ordering='lex');g=ctx.gens();z=ctx.constant(0);C=[[z for _ in range(12)]for _ in range(12)]
 for row,(i,j)in enumerate(PAIRS):C[i][j]=sum((fmpq_mpoly(c,ctx)*g[k]for k,c in enumerate(D['global_kernel_numerator'][row])if c!='0'),z);C[j][i]=-C[i][j]
 @functools.cache
 def pf(ix):
  if not ix:return ctx.constant(1)
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
 def group(q):
  dic={}
  for m,c in q.to_dict().items():vk=sum(int(m[j])<<(4*j)for j in range(12));pk=int(m[12])|(int(m[13])<<8)|(int(m[14])<<16);dic.setdefault(vk,[]).append((pk,int(c.numerator),int(c.denominator)))
  return dic
 data={'input_sha256':sha,'P':group(pf(tuple(range(6)))),'pfs':[group(pf(ix))for ix in itertools.combinations(range(12),8)]};cache.write_bytes(pickle.dumps(data,protocol=5));print('FRESH_EXACT_QQ_RAW_CACHE',cache.stat().st_size,time.monotonic()-st,flush=True)
@functools.cache
def inv(d):return pow(d,-1,p)
def blobs(dic):return{vk:struct.pack('<I',len(vals))+b''.join(struct.pack('<II',pk,num*inv(den)%p)for pk,num,den in vals)for vk,vals in dic.items()}
with outpath.open('wb')as out:
 out.write(struct.pack('<IIII',0x4153344D,p,5940,78))
 for pi,dic in enumerate(data['pfs']):
  bb=blobs(dic)
  for j in range(12):
   out.write(struct.pack('<II',12*pi+j,len(bb)));shift=1<<(4*j)
   for vk,blob in bb.items():out.write(struct.pack('<Q',vk+shift));out.write(blob)
 bb=blobs(data['P'])
 for j,(a,b)in enumerate(itertools.combinations_with_replacement(range(12),2)):
  out.write(struct.pack('<II',100000+j,len(bb)));shift=(1<<(4*a))+(1<<(4*b))
  for vk,blob in bb.items():out.write(struct.pack('<Q',vk+shift));out.write(blob)
report={'status':'FRESH_EXACT_QQ_SOURCE_REDUCED_AT_SELECTED_PRIME','prime':p,'input_sha256':sha,'sources':5940,'targets':78,'bytes':outpath.stat().st_size,'seconds':time.monotonic()-st};Path(str(outpath)+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
