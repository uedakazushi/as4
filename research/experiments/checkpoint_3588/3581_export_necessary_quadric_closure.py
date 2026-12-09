from pathlib import Path
import json,itertools,struct,mmap,time
from flint import nmod_mpoly_ctx,nmod_mpoly
st=time.monotonic();D=json.load(open('work/3576_necessary_quadric_pool.json'));quads=D['selected_quadrics'];p=1000000007;ctx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),p,ordering='lex');cubics=list(itertools.combinations_with_replacement(range(12),3));src=Path('work/3573_raw_Pf_all_quadratic_targets.bin');dest=Path('work/3581_fourteen_quadric_closure_targets.bin')
with src.open('rb')as inp,mmap.mmap(inp.fileno(),0,access=mmap.ACCESS_READ)as mm,dest.open('wb')as out:
 magic,prime,ns,nt=struct.unpack_from('<IIII',mm,0);assert prime==p and ns==5940 and nt==78;pos=16
 for _ in range(ns):
  _,n=struct.unpack_from('<II',mm,pos);pos+=8
  for _ in range(n):count=struct.unpack_from('<I',mm,pos+8)[0];pos+=12+8*count
 out.write(struct.pack('<IIII',magic,p,len(quads)*len(cubics),nt))
 for qi,q in enumerate(quads):
  groups={}
  for m,c in nmod_mpoly(q,ctx).to_dict().items():vk=sum(int(m[j])<<(4*j)for j in range(12));pk=int(m[12])|(int(m[13])<<8)|(int(m[14])<<16);groups.setdefault(vk,[]).append((pk,int(c)))
  blobs={vk:struct.pack('<I',len(vals))+b''.join(struct.pack('<II',pk,c)for pk,c in vals)for vk,vals in groups.items()}
  for j,ix in enumerate(cubics):
   out.write(struct.pack('<II',200000+qi*len(cubics)+j,len(blobs)));shift=sum(1<<(4*a)for a in ix)
   for vk,blob in blobs.items():out.write(struct.pack('<Q',vk+shift));out.write(blob)
 out.write(mm[pos:])
report={'status':'GF_NECESSARY_QUADRIC_DAG_CLOSURE_EXPORT','sources':len(quads)*364,'targets':78,'known_quadric_count':len(quads),'source_key':'200000+364*qi+lexcubicindex','quadric_source_strings':quads,'bytes':dest.stat().st_size,'seconds':time.monotonic()-st};Path('work/3581_closure_export_report.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k!='quadric_source_strings'},flush=True)
