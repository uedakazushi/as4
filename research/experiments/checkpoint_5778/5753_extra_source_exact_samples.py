from pathlib import Path
import json,gzip,sys,time
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly
sys.path.insert(0,'code');from first_I_double_cubic_point_exclusion import build_double_cubic_point_model
st=time.monotonic();m=build_double_cubic_point_model('.');point=json.load(gzip.open('work/5670_double_point_witnesses/tau9.json.gz','rt'));sourcecols=point['selected_source_columns'];monrows=point['selected_monomial_rows'];src0=m['normalized_sources'];qdata=json.load(open('work/5751_extra_source_column.json'));Q=sum((src0[j]*c for j,c in enumerate(qdata['combination_weights'])if c),m['tc'].constant(0));assert Q==fmpq_mpoly(qdata['q_polynomial'],m['tc']);mons=sorted({ex[:12]for p in src0+[m['normalized_P']*m['tc'].gen(j)for j in range(12)]for ex in p.monoms()});assert len(mons)==1360;wh={ex:i for i,ex in enumerate(mons)};r=1128

def vector(q):
 d={}
 for ex,co in q.to_dict().items():d.setdefault(wh[ex[:12]],{})[int(ex[12])]=co
 return {i:fmpq_poly([cs.get(k,0)for k in range(max(cs)+1)])for i,cs in d.items()}
src=[vector(src0[i])for i in sourcecols];dst=vector(Q);dest=Path('work/5753_extra_source_samples');dest.mkdir(exist_ok=True);limit=int(sys.argv[1])if len(sys.argv)>1 else 220;done=0
for at in range(1,600):
 if at in [2,4]:continue
 path=dest/(str(at)+'.json.gz')
 if path.exists():done+=1
 else:
  begin=time.monotonic();A=fmpq_mat(1360,r);B=fmpq_mat(1360,1)
  for j,col in enumerate(src):
   for i,p in col.items():A[i,j]=p(at)
  for i,p in dst.items():B[i,0]=p(at)
  AA=fmpq_mat([[A[i,j]for j in range(r)]for i in monrows]);BB=fmpq_mat([[B[i,0]]for i in monrows])
  try:Y=AA.solve(BB,algorithm='dixon')
  except ZeroDivisionError:print('EXTRA_COLUMN_SELECTED_SINGULAR_SKIP',at,flush=True);continue
  assert A*Y==B
  out={'status':'EXACT_QQ_POINT_EXTRA_COLUMN_MEMBERSHIP_NOT_GENERIC_PROOF','tau':at,'Y':[[str(Y[i,0])]for i in range(r)],'seconds':time.monotonic()-begin};tmp=path.with_suffix('.tmp')
  with gzip.GzipFile(str(tmp),'wb',mtime=0)as f:f.write(json.dumps(out,separators=(',',':')).encode())
  tmp.replace(path);done+=1;print('EXTRA_COLUMN_EXACT_QQ_ALL1360ROWS',done,at,'denbits',max(int(c.denominator).bit_length()for c in Y.entries()),'seconds',out['seconds'],flush=True)
 if done>=limit or time.monotonic()-st>100:break
print('EXTRA_COLUMN_SAMPLE_PREFIX_DONE',done,time.monotonic()-st,flush=True)
