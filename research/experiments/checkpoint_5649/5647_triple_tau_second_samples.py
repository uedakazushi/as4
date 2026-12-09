from pathlib import Path
import sys,time,json,gzip
sys.path.insert(0,'code')
from first_I_triple_cubic_finite_open_exclusion import build_triple_tau_original_model
from flint import fmpq,fmpq_poly,fmpq_mat
st=time.monotonic();m=build_triple_tau_original_model('.');src0=m['normalized_sources'];pp=m['normalized_P'];tc=m['tc'];selection=json.load(open('work/5646_triple_tau_dual_selection.json'));cols=selection['selected_source_columns'];monrows=selection['selected_monomial_rows'];r=len(cols);targets=[pp*tc.gen(j)for j in range(12)];mons=sorted({ex[:12]for q in src0+targets for ex in q.monoms()});wh={ex:i for i,ex in enumerate(mons)};assert len(mons)==1360 and r==1122;LL=json.load(open('work/5620_triple_tau_rational_reconstruction.json'))['linear_forms'];LL=[[ (fmpq_poly([fmpq(v)for v in q['n']]),fmpq_poly([fmpq(v)for v in q['d']]))for q in row]for row in LL]
def vec(q):
 d={}
 for ex,c in q.to_dict().items():d.setdefault(wh[ex[:12]],{})[int(ex[12])]=c
 return {i:fmpq_poly([a.get(k,0)for k in range(max(a)+1)])for i,a in d.items()}
src=[vec(src0[j])for j in cols];dst=[vec(q)for q in targets];dest=Path('work/5647_tau_second_samples');dest.mkdir(exist_ok=True);limit=int(sys.argv[1])if len(sys.argv)>1 else 50;done=0
for at in range(1,500):
 if at==4:continue
 path=dest/(str(at)+'.json.gz')
 if path.exists():done+=1
 else:
  begin=time.monotonic();A=fmpq_mat(1360,r);B=fmpq_mat(1360,12)
  for j,col in enumerate(src):
   for i,p in col.items():A[i,j]=p(at)
  for j,col in enumerate(dst):
   for i,p in col.items():B[i,j]=p(at)
  lv=fmpq_mat([[n(at)/d(at)for n,d in row]for row in LL]).transpose();target=B*lv;AA=fmpq_mat([[A[i,j]for j in range(r)]for i in monrows]);BB=fmpq_mat([[target[i,j]for j in range(6)]for i in monrows])
  try:Y=AA.solve(BB,algorithm='dixon')
  except ZeroDivisionError:print('AA2_SINGULAR_SKIP',at,flush=True);continue
  assert AA*Y==BB and A*Y==target
  report={'tau':at,'Y':[[str(Y[i,j])for j in range(6)]for i in range(r)],'seconds':time.monotonic()-begin};tmp=path.with_suffix('.tmp')
  with gzip.GzipFile(str(tmp),'wb',mtime=0)as out:out.write(json.dumps(report,separators=(',',':')).encode())
  tmp.replace(path);done+=1;print('PASS_SECOND_EXACT_QQ_SAMPLE_ALL1360ROWS',done,at,'maxdenbits',max(int(v.denominator).bit_length()for v in Y.entries()),report['seconds'],flush=True)
 if done>=limit:break
print('SECOND_SAMPLE_PREFIX_COMPLETED',done,time.monotonic()-st,flush=True)
