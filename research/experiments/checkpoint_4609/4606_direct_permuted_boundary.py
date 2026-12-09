from pathlib import Path
import json,itertools,math,struct,subprocess,time,sys
from flint import fmpq_mpoly_ctx
sys.path.insert(0,'code');from diagonal_original_sources import fresh_diagonal_sources
st=time.monotonic();base=fresh_diagonal_sources(Path.cwd());ctx=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(8)));n,*w=ctx.gens();zero=ctx.constant(0)
for tag,c in [('zero_permuted',0)]:
 perm=[4,0,7,2,5,1,6,3];ww=[w[j]for j in perm];sub=[n]+ww+[-c*ww[0]];Q=[p.compose(*sub)for p in base['Q']];F=[p.compose(*sub)for p in base['Pf']];polys=[q*w[i]*w[j]for q in Q for i,j in itertools.combinations_with_replacement(range(8),2)]+F;assert len(polys)==1035;out=Path('work/4602_boundary_'+tag);out.mkdir(exist_ok=True);path=out/'M4_input.bin';allrows=set()
 with path.open('wb')as f:
  f.write(struct.pack('<IIII',0x4153344C,330,1035,0))
  for key,p in enumerate(polys):
   groups={}
   for ex,co in p.to_dict().items():
    assert sum(ex[1:])==4;row=sum(int(e)<<(4*j)for j,e in enumerate(ex[1:]));groups.setdefault(row,{})[int(ex[0])]=co;allrows.add(row)
   den=math.lcm(*(int(co.denominator)for cs in groups.values()for co in cs.values()));content=math.gcd(*(int(co*den)for cs in groups.values()for co in cs.values()))or 1;f.write(struct.pack('<II',key,len(groups)))
   for row,cs in groups.items():
    f.write(struct.pack('<QI',row,len(cs)))
    for e,co in sorted(cs.items()):
     co=int(co*den)//content;s=str(co).encode();f.write(struct.pack('<II',e,len(s)));f.write(s)
 assert len(allrows)==330;records=[];total=0
 for run in range(10):
  prefix=out/('run'+str(run))
  with open(str(prefix)+'.txt','w')as f:r=subprocess.run(['work/4540_native_localization_logger',str(path),str(prefix),'70','--discover'],stdout=f,stderr=subprocess.STDOUT)
  assert r.returncode==0;rep=json.load(open(str(prefix)+'_report.json'));total+=rep['exact_QQ_pivots'];records.append(rep);print('DIRECT_BOUNDARY_PIVOTS',tag,run,total,rep['status'],time.monotonic()-st,flush=True)
  if rep['status']=='NO_SOURCE_PIVOT_TARGETS_REMAIN_UNPROVED':break
  path=Path(str(prefix)+'_state.bin')
 else:raise RuntimeError('BOUNDARY_TOO_MANY_SEGMENTS')
 assert total==330,('GENERIC_BOUNDARY_NOT_FULL_RANK',tag,total);report={'status':'EXACT_GENERIC_DIRECT_BOUNDARY_M4_FULL_RANK','linear_form':'W8+'+str(c)+'W0','rows':330,'columns':1035,'rank':total,'segments':records,'seconds':time.monotonic()-st};(out/'report.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS_GENERIC_DIRECT_BOUNDARY_FULL330',tag,time.monotonic()-st,flush=True)
