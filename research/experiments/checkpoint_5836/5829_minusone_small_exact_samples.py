from pathlib import Path
import json,gzip,sys,time
from flint import fmpq,fmpq_poly,fmpq_mat
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
second,sv,tv,cols,rows,rest=import_module('5828_minusone_old_chart_model').build_minusone_local_second();start=time.monotonic();r=len(cols);k=len(rest);targ=Path('work/5829_minusone_small_target_samples');kern=Path('work/5830_minusone_small_kernel_samples');targ.mkdir(exist_ok=True);kern.mkdir(exist_ok=True);limit=int(sys.argv[1])if len(sys.argv)>1 else 300;done=0;zero=fmpq_poly([])
for at in range(1,1200):
 if at in[2,4,12]:continue
 tp=targ/(str(at)+'.json.gz');kp=kern/(str(at)+'.json.gz')
 if tp.exists()and kp.exists():done+=1
 else:
  begin=time.monotonic();A=fmpq_mat(210,435);B=fmpq_mat(210,4)
  for j,v in enumerate(sv):
   for i,p in v.items():A[i,j]=p(at)
  for j,v in enumerate(tv):
   for i,p in v.items():B[i,j]=p(at)
  AA=fmpq_mat([[A[i,j]for j in cols]for i in rows]);BB=fmpq_mat([[B[i,j]for j in range(4)]for i in rows]);Krhs=fmpq_mat([[A[i,j]for i in rest]for j in cols])
  try:Y=AA.solve(BB,algorithm='dixon');X=AA.transpose().solve(Krhs,algorithm='dixon')
  except ZeroDivisionError:print('MINUSONE_SMALL_SELECTED_SINGULAR_SKIP',at,flush=True);continue
  Acols=fmpq_mat([[A[i,j]for j in cols]for i in range(210)]);assert Acols*Y==B;U=fmpq_mat([[A[i,j]for j in range(435)]for i in rows]);V=fmpq_mat([[A[i,j]for j in range(435)]for i in rest]);assert X.transpose()*U==V
  for path,M,nc,kind in[(tp,Y,4,'FOUR_TARGETS'),(kp,X,k,'ROW_KERNEL')]:
   out={'status':'EXACT_QQ_POINT_SMALL_'+kind+'_NOT_GENERIC_PROOF','tau':at,'Y':[[str(M[i,j])for j in range(nc)]for i in range(r)],'seconds':time.monotonic()-begin};tmp=path.with_suffix('.tmp')
   with gzip.GzipFile(str(tmp),'wb',mtime=0)as f:f.write(json.dumps(out,separators=(',',':')).encode())
   tmp.replace(path)
  done+=1
  if done%10==0 or done<3:print('MINUSONE_SMALL_EXACT_TARGET_AND_ALL435_KERNEL',done,at,'targetdenbits',max(int(c.denominator).bit_length()for c in Y.entries()),'kerneldenbits',max(int(c.denominator).bit_length()for c in X.entries()),'seconds',time.monotonic()-begin,flush=True)
 if done>=limit or time.monotonic()-start>65:break
print('MINUSONE_SMALL_SAMPLE_PREFIX_DONE',done,time.monotonic()-start,flush=True)
