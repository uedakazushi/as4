from pathlib import Path
import json,struct,time,math
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();d=json.load(open('work/5936_five_after_quadric_K_model.json'));lm=json.load(open('work/5907_six_free_marker_tests.json'));cx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));wc=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('k','tau'));V=wc.gens()[:5];images=[fmpq_mpoly(p,wc)for p in d['six_images']];Q=[fmpq_mpoly(p,wc)for p in d['quadrics']];Phi=[fmpq_mpoly(p,wc)for p in d['Phi33']];P=fmpq_mpoly(d['P'],wc);L=[fmpq_mpoly(p,cx).compose(*(images+list(wc.gens()[5:])))for p in lm['marker_linears']];sources=[q*V[i]*V[j]for q in Q for i in range(5)for j in range(i,5)]+Phi;targets=[P*ll for ll in L];path=Path('work/5940_five_all258_three_PL.bin');terms=0
with path.open('wb')as f:
 f.write(struct.pack('<IIII',0x4153344B,0,len(sources),len(targets)))
 for index,p in enumerate(sources+targets):
  den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;groups={}
  for ex,c in p.to_dict().items():assert c.denominator==1;row=sum(int(e)<<(4*j)for j,e in enumerate(ex[:5]));groups.setdefault(row,{})[int(ex[5])|(int(ex[6])<<8)]=int(c)
  f.write(struct.pack('<II',index,len(groups)))
  for row,dd in sorted(groups.items()):
   f.write(struct.pack('<QI',row,len(dd)))
   for packed,co in sorted(dd.items()):bs=str(co).encode();f.write(struct.pack('<II',packed,len(bs)));f.write(bs);terms+=1
report={'status':'EXACT_CONDITIONAL_FIVE_PL_MEMBERSHIP_INPUT_ONLY','sources':len(sources),'targets':len(targets),'all_degree4_rows':70,'target_linears':list(map(str,L)),'input_bytes':path.stat().st_size,'integer_terms':terms,'seconds':time.monotonic()-st};Path('work/5940_five_all258_three_PL.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
