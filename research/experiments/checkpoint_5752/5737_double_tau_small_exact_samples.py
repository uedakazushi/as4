from pathlib import Path
exec(Path('work/5733_double_tau_small_membership_build.py').read_text())
import gzip
from flint import fmpq_mat
startall=time.monotonic();dest=Path('work/5737_small_tau_samples');dest.mkdir(exist_ok=True);done=0;limit=int(sys.argv[1])if len(sys.argv)>1 else 100
for at in range(1,1200):
 if at in [2,4]:continue
 path=dest/(str(at)+'.json.gz')
 if path.exists():done+=1;continue
 begin=time.monotonic();A=fmpq_mat(210,194);B=fmpq_mat(210,4)
 for j,k in enumerate(cols):
  for i,p in sv[k].items():A[i,j]=p(at)
 for j,v in enumerate(bsel):
  for i,p in v.items():B[i,j]=p(at)
 AA=fmpq_mat([[A[i,j]for j in range(194)]for i in monrows]);BB=fmpq_mat([[B[i,j]for j in range(4)]for i in monrows])
 try:Y=AA.solve(BB,algorithm='dixon')
 except ZeroDivisionError:print('SMALL_SELECTED_SINGULAR_SKIP',at,flush=True);continue
 assert A*Y==B
 out={'status':'EXACT_QQ_POINT_SMALL_MEMBERSHIP_NOT_GENERIC_IDENTITY','tau':at,'Y':[[str(Y[i,j])for j in range(4)]for i in range(194)],'seconds':time.monotonic()-begin};tmp=path.with_suffix('.tmp')
 with gzip.GzipFile(str(tmp),'wb',mtime=0)as f:f.write(json.dumps(out,separators=(',',':')).encode())
 tmp.replace(path);done+=1;print('SMALL_EXACT_POINT_ALL210ROWS',done,at,'maxdenbits',max(int(c.denominator).bit_length()for c in Y.entries()),'seconds',out['seconds'],flush=True)
 if done>=limit or time.monotonic()-startall>65:break
print('SMALL_POINT_PREFIX_DONE',done,time.monotonic()-startall,flush=True)
