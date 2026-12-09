from pathlib import Path
import json,struct,subprocess
from flint import fmpq_mpoly_ctx
pc=fmpq_mpoly_ctx.get(('x','y','z'));x,y,z=pc.gens();row0=[x+y,x*x+1,y*y+2];row1=[x*y+3,y-2,x+5];base=[row0,row1,[a+2*b for a,b in zip(row0,row1)]];records=[]
for corruption,expected in [(0,2),(1,3)]:
 A=[row[:] for row in base];A[2][2]+=corruption;path=Path('work/4801_nonmonomial_control_'+str(expected)+'.bin');out='work/4801_nonmonomial_control_'+str(expected)
 with path.open('wb') as f:
  f.write(struct.pack('<IIII',0x4153344B,0,3,0))
  for j in range(3):
   f.write(struct.pack('<II',j,3))
   for i in range(3):
    d=A[i][j].to_dict();f.write(struct.pack('<QI',i,len(d)))
    for ex,c in d.items():
     assert c.denominator==1;s=str(c.numerator).encode();f.write(struct.pack('<II',int(ex[0])|(int(ex[1])<<8)|(int(ex[2])<<16),len(s)));f.write(s)
 with open(out+'.txt','w') as f:subprocess.run(['work/4801_parallel_source_generic_rank_engine',str(path),out,'10'],stdout=f,stderr=subprocess.STDOUT,check=True)
 r=json.load(open(out+'_report.json'));assert r['status']=='ALL_SOURCE_COLUMNS_ZERO_EXACT_GENERIC_RANK' and r['new_exact_generic_pivots']==expected;r['expected_generic_rank']=expected;records.append(r)
Path('work/4801_generic_rank_engine_controls.json').write_text(json.dumps({'status':'PASS_NONMONOMIAL_EXACT_RANK2_AND_CORRUPTED_RANK3_CONTROLS','records':records},indent=2)+'\n');print('PASS_NONMONOMIAL_EXACT_RANK2_AND_CORRUPTED_RANK3_CONTROLS',flush=True)
