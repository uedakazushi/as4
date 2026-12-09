from pathlib import Path
import json,random,struct,subprocess,time
from flint import fmpq_mpoly_ctx,nmod_mat
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('x','y','z'));x,y,z=pc.gens();rng=random.Random(4802)
def lin():return sum((rng.randrange(-3,4)*x**a*y**b for a in range(5) for b in range(5)),pc.constant(0))
U=[[lin() for k in range(3)] for i in range(12)];V=[[lin() for j in range(18)] for k in range(3)];A=[[sum((U[i][k]*V[k][j] for k in range(3)),pc.constant(0)) for j in range(18)] for i in range(12)];p=1000000007

def ev(a):return sum(int(c.numerator)*pow(int(c.denominator),-1,p)*2**ex[0]*3**ex[1] for ex,c in a.to_dict().items())%p
records=[]
for corruption,rank in [(0,3),(1,4)]:
 B=[row[:] for row in A];B[0][0]+=corruption;assert nmod_mat([[ev(a) for a in row] for row in B],p).rank()==rank;path=Path('work/4836_product_rank'+str(rank)+'.bin')
 with path.open('wb') as f:
  f.write(struct.pack('<IIII',0x4153344B,0,18,0))
  for j in range(18):
   f.write(struct.pack('<II',j,12))
   for i in range(12):
    d=B[i][j].to_dict();f.write(struct.pack('<QI',i,len(d)))
    for ex,c in d.items():
     assert c.denominator==1;ss=str(c.numerator).encode();f.write(struct.pack('<II',int(ex[0])|(int(ex[1])<<8),len(ss)));f.write(ss)
 paths=[]
 for tag,exe in [('sequential','work/4826_duplicate_aware_generic_rank_engine'),('parallel','work/4836_dense_source_rank_engine'),('parallel_repeat','work/4836_dense_source_rank_engine')]:
  out='work/4836_product_rank'+str(rank)+'_'+tag;paths.append(out)
  with open(out+'.txt','w') as f:subprocess.run([exe,str(path),out,'30'],stdout=f,stderr=subprocess.STDOUT,check=True)
  report=json.load(open(out+'_report.json'));assert report['status']=='ALL_SOURCE_COLUMNS_ZERO_EXACT_GENERIC_RANK' and report['new_exact_generic_pivots']==rank;records.append({'case':tag,'rank':rank,'report':report})
 for suffix in ['_pivots.txt','_operations.txt']:
  data=[Path(out+suffix).read_bytes() for out in paths];assert data[0]==data[1]==data[2],('PARALLEL_SEQUENCE_MISMATCH',rank,suffix)
report={'status':'PASS_CONSTRUCTED_UV_RANK3_AND_ONE_ENTRY_RANK4_SEQUENTIAL_PARALLEL_REPEATED_EXACT_OPERATION_IDENTITIES','records':records,'seconds':time.monotonic()-st};Path('work/4836_parallel_rank_product_controls.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
