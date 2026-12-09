from pathlib import Path
import json,mmap,struct,itertools,time
from flint import nmod_mpoly,nmod_mpoly_ctx
st=time.monotonic();src=Path('work/3544_raw_Pf_linear_and_quadric_targets.bin');dest=Path('work/3550_quadratically_augmented_degree5.bin');D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_four_necessary_quadrics.json'));indices=D['independent_record_indices'];p=1000000007;ctx=nmod_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'),p,ordering='lex')
with src.open('rb')as inp,mmap.mmap(inp.fileno(),0,access=mmap.ACCESS_READ)as mm:
 magic,prime,ns,nt=struct.unpack_from('<IIII',mm,0);assert magic==0x4153344D and prime==p and ns==5940;pos=16
 for _ in range(ns):
  _,n=struct.unpack_from('<II',mm,pos);pos+=8
  for _ in range(n):nn=struct.unpack_from('<I',mm,pos+8)[0];pos+=12+8*nn
 cubic=list(itertools.combinations_with_replacement(range(12),3));out=dest.open('wb');out.write(struct.pack('<IIII',magic,prime,ns+len(indices)*len(cubic),nt));out.write(mm[16:pos]);added_entries=0;added_terms=0
 for qi,record in enumerate(indices):
  groups={}
  for m,c in nmod_mpoly(D['records'][record]['quadric'],ctx).to_dict().items():
   assert sum(m[:12])==2;vk=sum(int(m[j])<<(4*j)for j in range(12));pk=int(m[12])|(int(m[13])<<8)|(int(m[14])<<16);groups.setdefault(vk,[]).append((pk,int(c)))
  co={vk:struct.pack('<I',len(t))+b''.join(struct.pack('<II',pk,c)for pk,c in t)for vk,t in groups.items()}
  for j,mon in enumerate(cubic):
   shift=sum(1<<(4*k)for k in mon);out.write(struct.pack('<II',200000+qi*len(cubic)+j,len(co)));buf=bytearray()
   for vk,blob in co.items():buf.extend(struct.pack('<Q',vk+shift));buf.extend(blob);added_entries+=1;added_terms+=struct.unpack('<I',blob[:4])[0]
   out.write(buf)
 out.write(mm[pos:]);out.close()
report={'status':'GF_SATURATION_DISCOVERY_SOURCES_AUGMENTED_WITH_FOUR_PROVED_NECESSARY_QUADRICS','prime':p,'raw_Pf_linear_sources':5940,'known_quadric_cubic_sources':len(indices)*len(cubic),'source_key_convention':'0..5939 rawPf*v; 200000+364*qi+j means independent_quadric[qi]*lexcubicVmon[j].','proved_quadric_record_indices':indices,'quadric_target_count':nt,'added_source_entries':added_entries,'added_source_parameter_terms':added_terms,'bytes':dest.stat().st_size,'seconds':time.monotonic()-st};Path('work/3550_augmented_source_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
