from pathlib import Path
exec(Path('work/5733_double_tau_small_membership_build.py').read_text())
import gzip
from flint import fmpq_mat
startall=time.monotonic();dest=Path('work/5746_small_kernel_samples');dest.mkdir(exist_ok=True);done=0;limit=int(sys.argv[1])if len(sys.argv)>1 else 260;rest=[i for i in range(210)if i not in monrows];assert len(rest)==16
for at in range(1,1200):
 if at in [2,4]:continue
 path=dest/(str(at)+'.json.gz')
 if path.exists():done+=1;continue
 begin=time.monotonic();A=fmpq_mat(210,435)
 for j,v in enumerate(sv):
  for i,p in v.items():A[i,j]=p(at)
 U=fmpq_mat([[A[i,j]for j in range(435)]for i in monrows]);V=fmpq_mat([[A[i,j]for j in range(435)]for i in rest]);AA=fmpq_mat([[A[i,j]for j in cols]for i in monrows]);BB=fmpq_mat([[A[i,j]for j in cols]for i in rest]).transpose()
 try:Y=AA.transpose().solve(BB,algorithm='dixon')
 except ZeroDivisionError:print('KERNEL_SELECTED_SINGULAR_SKIP',at,flush=True);continue
 assert AA.transpose()*Y==BB and Y.transpose()*U==V
 out={'status':'EXACT_QQ_POINT_ALL435_KERNEL_NOT_GENERIC_IDENTITY','tau':at,'Y':[[str(Y[i,j])for j in range(16)]for i in range(194)],'seconds':time.monotonic()-begin};tmp=path.with_suffix('.tmp')
 with gzip.GzipFile(str(tmp),'wb',mtime=0)as f:f.write(json.dumps(out,separators=(',',':')).encode())
 tmp.replace(path);done+=1;print('SMALL_ROW_KERNEL_POINT_ALL435SOURCES',done,at,'maxdenbits',max(int(c.denominator).bit_length()for c in Y.entries()),'seconds',out['seconds'],flush=True)
 if done>=limit or time.monotonic()-startall>65:break
print('KERNEL_POINT_PREFIX_DONE',done,time.monotonic()-startall,flush=True)
