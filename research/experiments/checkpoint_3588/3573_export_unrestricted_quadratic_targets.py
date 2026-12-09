from pathlib import Path
import json,mmap,struct,time,itertools,functools,sys
from flint import nmod_mpoly,nmod_mpoly_ctx
sys.path.insert(0,'code');from scalar_quarter_fixed_projection_kernel import PAIRS
st=time.monotonic();src=Path('work/3544_raw_Pf_linear_and_quadric_targets.bin');dest=Path('work/3573_raw_Pf_all_quadratic_targets.bin');D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));p=1000000007;ctx=nmod_mpoly_ctx.get(tuple('v'+str(i)for i in range(12))+('x','y','t'),p,ordering='lex');g=ctx.gens();v=g[:12];z=ctx.constant(0);C=[[z for _ in range(6)]for _ in range(6)]
for row,(i,j)in enumerate(PAIRS):
 if j<6:C[i][j]=sum((nmod_mpoly(c,ctx)*v[k]for k,c in enumerate(D['global_kernel_numerator'][row])if c!='0'),z);C[j][i]=-C[i][j]
@functools.cache
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
P=pf(tuple(range(6)));groups={}
for m,c in P.to_dict().items():vk=sum(int(m[j])<<(4*j)for j in range(12));pk=int(m[12])|(int(m[13])<<8)|(int(m[14])<<16);groups.setdefault(vk,[]).append((pk,int(c)))
blobs={vk:struct.pack('<I',len(vals))+b''.join(struct.pack('<II',pk,c)for pk,c in vals)for vk,vals in groups.items()};qmons=list(itertools.combinations_with_replacement(range(12),2))
with src.open('rb')as f,mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)as mm,dest.open('wb')as out:
 magic,prime,ns,nt=struct.unpack_from('<IIII',mm,0);assert prime==p and ns==5940;pos=16
 for _ in range(ns):
  _,n=struct.unpack_from('<II',mm,pos);pos+=8
  for _ in range(n):count=struct.unpack_from('<I',mm,pos+8)[0];pos+=12+8*count
 out.write(struct.pack('<IIII',magic,p,ns,len(qmons)));out.write(mm[16:pos])
 for j,(a,b)in enumerate(qmons):
  out.write(struct.pack('<II',100000+j,len(blobs)));shift=(1<<(4*a))+(1<<(4*b))
  for vk,blob in blobs.items():out.write(struct.pack('<Q',vk+shift));out.write(blob)
report={'status':'GF_UNRESTRICTED_QUADRIC_TARGET_EXPORT','sources':ns,'targets':78,'target_definition':'Target index j=lex combination_with_replacement(12,2): P*v_a*v_b. No preselected Q183 module restriction.','prime':p,'P_terms':len(P),'bytes':dest.stat().st_size,'seconds':time.monotonic()-st};Path('work/3573_unrestricted_target_export_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
