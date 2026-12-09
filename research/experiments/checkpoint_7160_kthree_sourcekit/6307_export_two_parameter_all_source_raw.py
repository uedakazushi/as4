from pathlib import Path
import json,struct,time,hashlib
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();s=json.load(open('work/6300_two_parameter_double_root_original_source.json'));ctx=fmpq_mpoly_ctx.get(tuple('z'+str(j)for j in range(12))+('k','tau'));Z=ctx.gens()[:12];Q=[fmpq_mpoly(t,ctx)for t in s['quadrics']];Phi=[fmpq_mpoly(t,ctx)for t in s['original_all495_Pf8']];P=fmpq_mpoly(s['P'],ctx);source=[q*Z[i]*Z[j]for q in Q for i in range(12)for j in range(i,12)]+Phi;targets=[P*z for z in Z];out=Path('work/6307_two_parameter_original_all_source.bin');ncoeff=0
with out.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,len(source),len(targets)))
 for key,p in list(enumerate(source))+[(3000+j,p)for j,p in enumerate(targets)]:
  groups={}
  for ex,c in p.to_dict().items():
   assert sum(ex[:12])==4 and c.denominator==1 and max(ex[12:])<256;row=sum(int(e)<<(4*j)for j,e in enumerate(ex[:12]));packed=int(ex[12])|(int(ex[13])<<8);groups.setdefault(row,{})[packed]=int(c)
  f.write(struct.pack('<II',key,len(groups)))
  for row,dd in sorted(groups.items()):
   f.write(struct.pack('<QI',row,len(dd)))
   for e,c in sorted(dd.items()):v=str(c).encode();f.write(struct.pack('<II',e,len(v)));f.write(v);ncoeff+=1
report={'status':'TWO_PARAMETER_FRESH_RAW_ALL_ORIGINAL1665_SOURCES_AND12_PW_TARGETS_NO_NECESSITY_PROOF','source_count':len(source),'target_count':len(targets),'coefficient_count':ncoeff,'binary_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'binary_bytes':out.stat().st_size,'seconds':time.monotonic()-st};Path('work/6307_two_parameter_original_all_source.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
